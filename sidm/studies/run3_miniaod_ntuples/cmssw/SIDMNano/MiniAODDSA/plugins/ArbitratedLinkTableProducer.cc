// Arbitrated-identity links between DSA tracks and prompt PAT muons, for comparison with the cross-cleaning columns
// of MiniAODDSAMuonTableProducer. Development only; it writes two tables and changes no other.
//
// Per DSA track, through the displaced PAT muon whose standalone track is that track (the kinematic link of
// MiniAODDSAMuonTableProducer):
//   prompt candidates (TMS): every muon of `muons` that is global, or tracker and TrackerMuonArbitrated, and has a
//     tunePMuonBestTrack;
//   arbitration mask A = BestInChamberByDR | BelongsToTrackByDR (both bits), and its DX twin;
//   nArb: DT and CSC segment matches of the displaced PAT muon passing the mask, over all its chambers;
//   nShared(TMS): in each chamber both muons have a match in (same raw DetId), the displaced muon's masked segments
//     with a masked segment of the TMS within minPositionDiff in local x and in local y;
//   proximity: the TMS tuneP track (vertex, momentum, charge, no errors) propagated to its point of closest approach
//     to a reference position of the DSA track, its innermost position: the innermost valid hit of the track's own
//     TrackExtra, else the innermost masked segment of the displaced PAT muon, else none. dR_pd: momentum direction
//     there against the direction of the reference position; dR_pp: propagated position against reference position;
//     a failed propagation uses the direction of the tuneP track at its reference point for both. dR_std: (eta, phi)
//     of the DSA track against those of the tuneP track.
//   The alternative reference (columns *Alt) inserts, after the own extra, the innermost valid hit of the displaced
//   PAT muon's standalone track when its extra is one of displacedMuonTrackExtras (MiniAOD keeps some).
// The table <name> has one row per DSA track (summaries over the TMS, and the window sets below); <name>Pair one row
// per (DSA track, TMS); <name>Seg one row per segment match tested by the window sets; <name>MuPair one row per pair
// (j < k) of the first five muons of the Muon table, with the distance between their extrapolated positions at the
// first muon station where both have a chamber match (lowest station number, DT before CSC; in that station the
// chamber match of each muon with the smallest dist(), i.e. crossed deepest inside, its local x, y taken to global).
// DSA tracks without a displaced PAT muon have no rows in <name>Pair and the summaries -1 / 999.
//
// Two window variants of the shared-segment count of MiniAODDSAMuonTableProducer (definition G and its successor),
// with its propagation of the DSA track to the chambers of the segment matches of the first five muons of the Muon
// table, its restriction to stations with valid DSA hits, one count per chamber, and its rule that a DT segment
// without a phi (z) projection is not tested in x (y):
//   Wnoy: |dx| < 3 cm x max(1, 20 GeV / pT), no cut in y;
//   Wcms: |dx| < 3 cm, or dx^2 < 9 (xErr(segment)^2 + sigma_x(propagated DSA state)^2), no cut in y (the segment-to-
//     track test of the muon identification with maxAbsDx 3, maxAbsPullX 3 and no y cut);
//   controls: WnoyY = Wnoy with |dy| < 5 cm x max(1, 20 GeV / pT) (the successor), WcmsY = |dx| < 3 cm and |dy| < 5 cm
//     (definition G, fixed window).
// Each set is written as match slots <set>_muonMatch1..5(idx), ordered as the producer orders them; the table
// <name>Seg has one row per (DSA track, muon, chamber, segment match) with the distances, errors and pull.

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <set>

#include "DataFormats/Math/interface/deltaR.h"
#include "DataFormats/Math/interface/deltaPhi.h"
#include "DataFormats/MuonDetId/interface/MuonSubdetId.h"
#include "DataFormats/MuonReco/interface/MuonSegmentMatch.h"
#include "DataFormats/MuonReco/interface/MuonSelectors.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackExtra.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "Geometry/CommonTopologies/interface/GlobalTrackingGeometry.h"
#include "Geometry/Records/interface/GlobalTrackingGeometryRecord.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
#include "TrackingTools/GeomPropagators/interface/Propagator.h"
#include "TrackingTools/Records/interface/TrackingComponentsRecord.h"
#include "TrackingTools/TrajectoryParametrization/interface/GlobalTrajectoryParameters.h"
#include "TrackingTools/TrajectoryState/interface/FreeTrajectoryState.h"
#include "TrackingTools/TrajectoryState/interface/TrajectoryStateTransform.h"

#include "SIDMNano/MiniAODDSA/interface/GeometricMatchTools.h"
#include "SIDMNano/MiniAODDSA/interface/MuonSegmentTools.h"

namespace {
  constexpr unsigned int kMaskDR =
      reco::MuonSegmentMatch::BestInChamberByDR | reco::MuonSegmentMatch::BelongsToTrackByDR;
  constexpr unsigned int kMaskDX =
      reco::MuonSegmentMatch::BestInChamberByDX | reco::MuonSegmentMatch::BelongsToTrackByDX;

  bool isMuonChamber(const reco::MuonChamberMatch& c) {
    return c.detector() == MuonSubdetId::DT || c.detector() == MuonSubdetId::CSC;
  }

  int countMasked(const pat::Muon& mu, unsigned int mask) {
    int n = 0;
    for (auto const& c : mu.matches()) {
      if (!isMuonChamber(c))
        continue;
      for (auto const& s : c.segmentMatches)
        n += s.isMask(mask);
    }
    return n;
  }

  // displaced muon's masked segments with a masked segment of the TMS at the same local x and y in the same chamber
  int countShared(const pat::Muon& disp, const pat::Muon& tms, unsigned int mask, float minDiff) {
    int n = 0;
    for (auto const& c : disp.matches()) {
      if (!isMuonChamber(c))
        continue;
      for (auto const& s : c.segmentMatches) {
        if (!s.isMask(mask))
          continue;
        bool found = false;
        for (auto const& ct : tms.matches()) {
          if (found || ct.id.rawId() != c.id.rawId())
            continue;
          for (auto const& st : ct.segmentMatches) {
            if (st.isMask(mask) && std::fabs(st.x - s.x) < minDiff && std::fabs(st.y - s.y) < minDiff) {
              found = true;
              break;
            }
          }
        }
        n += found;
      }
    }
    return n;
  }

  // innermost (smallest distance to the origin) valid DT or CSC hit of a track read through its extra
  bool innermostHit(const reco::Track& track, const GlobalTrackingGeometry& geometry, GlobalPoint& out) {
    bool any = false;
    for (auto const& hit : track.recHits()) {
      if (!hit->isValid())
        continue;
      DetId id = hit->geographicalId();
      if (id.det() != DetId::Muon || (id.subdetId() != MuonSubdetId::DT && id.subdetId() != MuonSubdetId::CSC))
        continue;
      const GeomDet* det = geometry.idToDet(id);
      if (det == nullptr)
        continue;
      GlobalPoint p = det->surface().toGlobal(hit->localPosition());
      if (!any || p.mag() < out.mag()) {
        out = p;
        any = true;
      }
    }
    return any;
  }

  // innermost masked segment match of a PAT muon (global position of the segment in its chamber)
  bool innermostSegment(const pat::Muon& mu, unsigned int mask, const GlobalTrackingGeometry& geometry, GlobalPoint& out) {
    bool any = false;
    for (auto const& c : mu.matches()) {
      if (!isMuonChamber(c))
        continue;
      const GeomDet* det = geometry.idToDet(c.id);
      if (det == nullptr)
        continue;
      for (auto const& s : c.segmentMatches) {
        if (!s.isMask(mask))
          continue;
        GlobalPoint p = det->surface().toGlobal(LocalPoint(s.x, s.y, 0.));
        if (!any || p.mag() < out.mag()) {
          out = p;
          any = true;
        }
      }
    }
    return any;
  }

  struct Proximity {
    float dRpd = 999, dRpp = 999;
    int propOk = -1;  // -1 no reference position, 0 propagation failed (fallback), 1 propagated
  };

  Proximity proximity(const reco::Track& tuneP,
                      bool hasRef,
                      const GlobalPoint& ref,
                      const MagneticField* field,
                      const Propagator& propagator) {
    Proximity p;
    if (!hasRef)
      return p;
    GlobalPoint vtx(tuneP.vx(), tuneP.vy(), tuneP.vz());
    GlobalVector mom(tuneP.px(), tuneP.py(), tuneP.pz());
    FreeTrajectoryState fts(GlobalTrajectoryParameters(vtx, mom, tuneP.charge(), field));
    FreeTrajectoryState out = propagator.propagate(fts, ref);
    if (out.momentum().mag2() > 0) {
      p.propOk = 1;
      p.dRpd = reco::deltaR(out.momentum().eta(), out.momentum().phi(), ref.eta(), ref.phi());
      p.dRpp = reco::deltaR(out.position().eta(), out.position().phi(), ref.eta(), ref.phi());
    } else {
      p.propOk = 0;
      p.dRpd = p.dRpp = reco::deltaR(tuneP.eta(), tuneP.phi(), ref.eta(), ref.phi());
    }
    return p;
  }

  bool sameTrack(const reco::Track& a, const reco::Track& b) {
    auto close = [](double x, double y) { return std::abs(x - y) <= 1e-9 * std::max(1.0, std::abs(x)); };
    return a.charge() == b.charge() && close(a.pt(), b.pt()) && close(a.eta(), b.eta()) && close(a.phi(), b.phi()) &&
           close(a.chi2(), b.chi2()) && close(a.ndof(), b.ndof());
  }

  bool sameMuon(const pat::Muon& a, const pat::Muon& b) {
    return a.charge() == b.charge() && std::abs(a.pt() - b.pt()) <= 1e-6 * a.pt() && std::abs(a.eta() - b.eta()) < 1e-6 &&
           std::abs(reco::deltaPhi(a.phi(), b.phi())) < 1e-6;
  }
}  // namespace

class ArbitratedLinkTableProducer : public edm::global::EDProducer<> {
public:
  ArbitratedLinkTableProducer(const edm::ParameterSet& iConfig)
      : name_(iConfig.getParameter<std::string>("name")),
        minPositionDiff_(iConfig.getParameter<double>("minPositionDiff")),
        dsaTag_(consumes<std::vector<reco::Track>>(iConfig.getParameter<edm::InputTag>("dsaMuons"))),
        tmsTag_(consumes<std::vector<pat::Muon>>(iConfig.getParameter<edm::InputTag>("muons"))),
        tableMuonTag_(consumes<std::vector<pat::Muon>>(iConfig.getParameter<edm::InputTag>("tableMuons"))),
        dispTag_(consumes<std::vector<pat::Muon>>(iConfig.getParameter<edm::InputTag>("displacedMuons"))),
        extrasTag_(consumes<reco::TrackExtraCollection>(iConfig.getParameter<edm::InputTag>("displacedMuonTrackExtras"))),
        geometryToken_(esConsumes()),
        fieldToken_(esConsumes()),
        propagatorToken_(esConsumes(edm::ESInputTag("", iConfig.getParameter<std::string>("propagator")))) {
    produces<nanoaod::FlatTable>();
    produces<nanoaod::FlatTable>("pair");
    produces<nanoaod::FlatTable>("seg");
    produces<nanoaod::FlatTable>("mupair");
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<std::string>("name", "DSAArb")->setComment("name of the per-DSA table; the pair table is <name>Pair");
    desc.add<edm::InputTag>("dsaMuons", edm::InputTag("displacedStandAloneMuons"));
    desc.add<edm::InputTag>("muons", edm::InputTag("slimmedMuons"))->setComment("prompt candidates are taken from it");
    desc.add<edm::InputTag>("tableMuons", edm::InputTag("linkedObjects", "muons"))
        ->setComment("muons of the Muon table; a TMS found in it gets its index (muIdx), else -1");
    desc.add<edm::InputTag>("displacedMuons", edm::InputTag("slimmedDisplacedMuons"));
    desc.add<edm::InputTag>("displacedMuonTrackExtras", edm::InputTag("slimmedDisplacedMuonTrackExtras"));
    desc.add<std::string>("propagator", "SteppingHelixPropagatorAlong");
    desc.add<double>("minPositionDiff", 1e-6)->setComment("segment identity: |dx| and |dy| below this (cm)");
    descriptions.add("ArbitratedLinkTable", desc);
  }

private:
  void produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup& iSetup) const override {
    const auto& dsa = iEvent.get(dsaTag_);
    const auto& muons = iEvent.get(tmsTag_);
    const auto& tableMuons = iEvent.get(tableMuonTag_);
    const auto& disp = iEvent.get(dispTag_);
    const edm::ProductID extrasID = iEvent.getHandle(extrasTag_).id();
    const GlobalTrackingGeometry& geometry = iSetup.getData(geometryToken_);
    const MagneticField* field = &iSetup.getData(fieldToken_);
    std::unique_ptr<Propagator> propagator(iSetup.getData(propagatorToken_).clone());
    const auto wCols = windowSets(dsa, tableMuons, field, *propagator, geometry, iEvent);
    muonPairs(tableMuons, geometry, iEvent);

    // prompt candidates and their index in the Muon table
    std::vector<unsigned int> tms;
    std::vector<int> tmsMuIdx;
    for (unsigned int j = 0; j < muons.size(); j++) {
      const pat::Muon& m = muons[j];
      if (!(m.isGlobalMuon() || (m.isTrackerMuon() && m.muonID("TrackerMuonArbitrated"))))
        continue;
      if (m.tunePMuonBestTrack().isNull())
        continue;
      tms.push_back(j);
      int mi = -1;
      for (unsigned int k = 0; k < tableMuons.size() && mi < 0; k++)
        if (sameMuon(m, tableMuons[k]))
          mi = k;
      tmsMuIdx.push_back(mi);
    }

    std::vector<int> cDisp, cNArb, cNArbDX, cRung, cRungAlt, cNTms;
    std::vector<float> cMaxF, cMaxFDX, cMinPd, cMinPp, cMinStd, cMinPdAlt, cMinPpAlt;
    std::vector<int> pDsa, pTms, pMu, pIsGlobal, pNSh, pNShDX, pProp, pPropAlt;
    std::vector<float> pPd, pPp, pStd, pPdAlt, pPpAlt;

    for (unsigned int i = 0; i < dsa.size(); i++) {
      const reco::Track& track = dsa[i];
      int link = -1;
      for (unsigned int k = 0; k < disp.size() && link < 0; k++) {
        reco::TrackRef sa = disp[k].standAloneMuon();
        if (sa.isNonnull() && sameTrack(*sa, track))
          link = k;
      }
      cDisp.push_back(link);
      if (link < 0) {
        for (auto* v : {&cNArb, &cNArbDX, &cNTms})
          v->push_back(-1);
        cRung.push_back(-1);
        cRungAlt.push_back(-1);
        for (auto* v : {&cMaxF, &cMaxFDX})
          v->push_back(-1);
        for (auto* v : {&cMinPd, &cMinPp, &cMinStd, &cMinPdAlt, &cMinPpAlt})
          v->push_back(999);
        continue;
      }
      const pat::Muon& dmu = disp[link];
      const int nArb = countMasked(dmu, kMaskDR), nArbDX = countMasked(dmu, kMaskDX);

      // reference position: 1 own extra, 2 innermost masked segment, 0 none; alternative: 3 extra of the displaced
      // muon's standalone track from the stored extras, between 1 and 2
      GlobalPoint ref, refAlt;
      int rung = 0, rungAlt = 0;
      if (track.extra().isNonnull() && track.extra().isAvailable() && innermostHit(track, geometry, ref))
        rung = 1;
      else if (innermostSegment(dmu, kMaskDR, geometry, ref))
        rung = 2;
      if (rung == 1) {
        rungAlt = 1;
        refAlt = ref;
      } else {
        reco::TrackRef sa = dmu.standAloneMuon();
        bool exOk = sa->extra().isNonnull() && sa->extra().id() == extrasID && sa->extra().isAvailable();
        if (exOk && innermostHit(*sa, geometry, refAlt))
          rungAlt = 3;
        else if (rung == 2) {
          rungAlt = 2;
          refAlt = ref;
        }
      }

      float maxF = -1, maxFDX = -1, minPd = 999, minPp = 999, minStd = 999, minPdAlt = 999, minPpAlt = 999;
      for (unsigned int t = 0; t < tms.size(); t++) {
        const pat::Muon& m = muons[tms[t]];
        const reco::Track& tp = *m.tunePMuonBestTrack();
        const int nSh = countShared(dmu, m, kMaskDR, minPositionDiff_);
        const int nShDX = countShared(dmu, m, kMaskDX, minPositionDiff_);
        const float f = nArb > 0 ? float(nSh) / nArb : -1;
        const float fDX = nArbDX > 0 ? float(nShDX) / nArbDX : -1;
        Proximity px = proximity(tp, rung > 0, ref, field, *propagator);
        Proximity pa = rungAlt == rung ? px : proximity(tp, rungAlt > 0, refAlt, field, *propagator);
        const float dStd = reco::deltaR(track.eta(), track.phi(), tp.eta(), tp.phi());
        maxF = std::max(maxF, f);
        maxFDX = std::max(maxFDX, fDX);
        minPd = std::min(minPd, px.dRpd);
        minPp = std::min(minPp, px.dRpp);
        minPdAlt = std::min(minPdAlt, pa.dRpd);
        minPpAlt = std::min(minPpAlt, pa.dRpp);
        minStd = std::min(minStd, dStd);
        pDsa.push_back(i);
        pTms.push_back(tms[t]);
        pMu.push_back(tmsMuIdx[t]);
        pIsGlobal.push_back(m.isGlobalMuon());
        pNSh.push_back(nSh);
        pNShDX.push_back(nShDX);
        pPd.push_back(px.dRpd);
        pPp.push_back(px.dRpp);
        pProp.push_back(px.propOk);
        pPdAlt.push_back(pa.dRpd);
        pPpAlt.push_back(pa.dRpp);
        pPropAlt.push_back(pa.propOk);
        pStd.push_back(dStd);
      }
      cNArb.push_back(nArb);
      cNArbDX.push_back(nArbDX);
      cNTms.push_back(tms.size());
      cRung.push_back(rung);
      cRungAlt.push_back(rungAlt);
      cMaxF.push_back(maxF);
      cMaxFDX.push_back(maxFDX);
      cMinPd.push_back(minPd);
      cMinPp.push_back(minPp);
      cMinStd.push_back(minStd);
      cMinPdAlt.push_back(minPdAlt);
      cMinPpAlt.push_back(minPpAlt);
    }

    auto tab = std::make_unique<nanoaod::FlatTable>(dsa.size(), name_, false, false);
    tab->addColumn<int>("dispIdx", cDisp, "index of the displaced PAT muon whose standalone track is this DSA track; -1 none");
    tab->addColumn<int>("nArb", cNArb, "DT+CSC segment matches of the displaced PAT muon with BestInChamberByDR and BelongsToTrackByDR; -1 no displaced muon");
    tab->addColumn<int>("nArbDX", cNArbDX, "the same with BestInChamberByDX and BelongsToTrackByDX");
    tab->addColumn<int>("nTms", cNTms, "prompt candidates in the event; -1 no displaced muon");
    tab->addColumn<int>("refRung", cRung, "reference position: 1 innermost valid hit of the own extra, 2 innermost masked segment, 0 none, -1 no displaced muon");
    tab->addColumn<int>("refRungAlt", cRungAlt, "alternative reference: as refRung, 3 innermost hit of the displaced muon's stored standalone extra");
    tab->addColumn<float>("maxF", cMaxF, "max over prompt candidates of nShared / nArb (-1 if nArb = 0 or none)");
    tab->addColumn<float>("maxFDX", cMaxFDX, "the same with the DX mask");
    tab->addColumn<float>("minDRpd", cMinPd, "min over prompt candidates of dR(propagated momentum, reference position); 999 none");
    tab->addColumn<float>("minDRpp", cMinPp, "min of dR(propagated position, reference position); 999 none");
    tab->addColumn<float>("minDRstd", cMinStd, "min of dR(DSA track, tuneP track) in (eta, phi); 999 none");
    tab->addColumn<float>("minDRpdAlt", cMinPdAlt, "minDRpd with the alternative reference");
    tab->addColumn<float>("minDRppAlt", cMinPpAlt, "minDRpp with the alternative reference");
    for (auto const& [n, v] : wCols)
      tab->addColumn<float>(n, v, "match slot of the window set (see the header of this file)");
    iEvent.put(std::move(tab));

    auto pt = std::make_unique<nanoaod::FlatTable>(pDsa.size(), name_ + "Pair", false, false);
    pt->addColumn<int>("dsaIdx", pDsa, "index of the DSA track");
    pt->addColumn<int>("tmsIdx", pTms, "index of the prompt candidate in the input muons");
    pt->addColumn<int>("muIdx", pMu, "its index in the Muon table, -1 if absent");
    pt->addColumn<int>("isGlobal", pIsGlobal, "prompt candidate is a global muon");
    pt->addColumn<int>("nShared", pNSh, "shared masked segments (DR mask)");
    pt->addColumn<int>("nSharedDX", pNShDX, "shared masked segments (DX mask)");
    pt->addColumn<float>("dRpd", pPd, "dR(propagated momentum, reference position); 999 no reference");
    pt->addColumn<float>("dRpp", pPp, "dR(propagated position, reference position); 999 no reference");
    pt->addColumn<int>("propOk", pProp, "1 propagated, 0 failed (dR of the tuneP direction used), -1 no reference");
    pt->addColumn<float>("dRpdAlt", pPdAlt, "dRpd with the alternative reference");
    pt->addColumn<float>("dRppAlt", pPpAlt, "dRpp with the alternative reference");
    pt->addColumn<int>("propOkAlt", pPropAlt, "propOk with the alternative reference");
    pt->addColumn<float>("dRstd", pStd, "dR(DSA track, tuneP track) in (eta, phi)");
    iEvent.put(std::move(pt), "pair");
  }

  std::string name_;
  float minPositionDiff_;
  edm::EDGetTokenT<std::vector<reco::Track>> dsaTag_;
  edm::EDGetTokenT<std::vector<pat::Muon>> tmsTag_;
  edm::EDGetTokenT<std::vector<pat::Muon>> tableMuonTag_;
  edm::EDGetTokenT<std::vector<pat::Muon>> dispTag_;
  edm::EDGetTokenT<reco::TrackExtraCollection> extrasTag_;
  edm::ESGetToken<GlobalTrackingGeometry, GlobalTrackingGeometryRecord> geometryToken_;
  edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> fieldToken_;
  edm::ESGetToken<Propagator, TrackingComponentsRecord> propagatorToken_;

  // distance of two muons at the first station both cross (table <name>MuPair)
  void muonPairs(const std::vector<pat::Muon>& muons, const GlobalTrackingGeometry& geometry, edm::Event& iEvent) const {
    // per muon: (subdet, station) -> chamber match crossed deepest inside
    const unsigned int n = std::min<unsigned int>(5, muons.size());
    std::vector<std::map<std::pair<int, int>, const reco::MuonChamberMatch*>> best(n);
    for (unsigned int j = 0; j < n; j++)
      for (auto const& c : muons[j].matches()) {
        if (!isMuonChamber(c))
          continue;
        auto key = std::make_pair(c.detector(), c.station());
        auto it = best[j].find(key);
        if (it == best[j].end() || c.dist() < it->second->dist())
          best[j][key] = &c;
      }
    std::vector<int> pJ, pK, pSub, pSt;
    std::vector<float> pDist;
    for (unsigned int j = 0; j < n; j++)
      for (unsigned int k = j + 1; k < n; k++) {
        int sub = 0, st = 0;
        float d = -1;
        for (auto const& [key, cj] : best[j]) {
          auto ik = best[k].find(key);
          if (ik == best[k].end())
            continue;
          // lowest station, DT (1) before CSC (2) on a tie
          if (st == 0 || key.second < st || (key.second == st && key.first < sub)) {
            const GeomDet* dj = geometry.idToDet(cj->id);
            const GeomDet* dk = geometry.idToDet(ik->second->id);
            if (dj == nullptr || dk == nullptr)
              continue;
            GlobalPoint a = dj->surface().toGlobal(LocalPoint(cj->x, cj->y, 0.));
            GlobalPoint b = dk->surface().toGlobal(LocalPoint(ik->second->x, ik->second->y, 0.));
            sub = key.first;
            st = key.second;
            d = (a - b).mag();
          }
        }
        pJ.push_back(j);
        pK.push_back(k);
        pSub.push_back(sub);
        pSt.push_back(st);
        pDist.push_back(d);
      }
    auto tab = std::make_unique<nanoaod::FlatTable>(pJ.size(), name_ + "MuPair", false, false);
    tab->addColumn<int>("j", pJ, "index of the first muon in the Muon table");
    tab->addColumn<int>("k", pK, "index of the second muon (k > j, both among the first five)");
    tab->addColumn<int>("subdet", pSub, "subdetector of the first station both muons cross: 1 DT, 2 CSC; 0 none");
    tab->addColumn<int>("station", pSt, "that station; 0 none");
    tab->addColumn<float>("dist", pDist, "distance of the two extrapolated positions in that station (cm); -1 none");
    iEvent.put(std::move(tab), "mupair");
  }

  // the four window sets: writes the segment table, returns the match-slot columns of the per-DSA table
  static constexpr int kNSets = 4;
  inline static const std::string kSetNames[kNSets] = {"Wnoy", "Wcms", "WnoyY", "WcmsY"};

  std::vector<std::pair<std::string, std::vector<float>>> windowSets(const std::vector<reco::Track>& dsa,
                  const std::vector<pat::Muon>& muons,
                  const MagneticField* field,
                  const Propagator& propagator,
                  const GlobalTrackingGeometry& geometry,
                  edm::Event& iEvent) const {
    const sidmnano::Window noY{3., 1e30, 3., 1e30, true}, withY{3., 5., 3., 5., true};
    std::vector<float> slotN[kNSets][5], slotI[kNSets][5];
    std::vector<int> sDsa, sMu, sRaw, sSub, sSt, sPhi, sZed, sHit, sProp, sPass[kNSets];
    std::vector<float> sDx, sDy, sSegXE, sSegYE, sTrkXE, sTrkYE, sPull;
    for (unsigned int i = 0; i < dsa.size(); i++) {
      const reco::Track& track = dsa[i];
      FreeTrajectoryState fts = trajectoryStateTransform::initialFreeState(track, field);
      auto hitStations = sidmnano::stationsWithValidHits(track.hitPattern());
      const double scale = sidmnano::windowScale(20., float(track.pt()));
      std::map<uint32_t, sidmnano::ChamberState> cache;
      std::vector<int> shared[kNSets];
      for (unsigned int j = 0; j < muons.size() && j < 5; j++) {
        std::set<uint32_t> chambers[kNSets];
        for (auto const& chamber : muons[j].matches()) {
          int subdet = chamber.detector();
          if ((subdet != MuonSubdetId::DT && subdet != MuonSubdetId::CSC) || chamber.segmentMatches.empty())
            continue;
          uint32_t raw = chamber.id.rawId();
          auto it = cache.find(raw);
          if (it == cache.end())
            it = cache.emplace(raw, sidmnano::propagateToChamber(fts, chamber.id, propagator, geometry)).first;
          const sidmnano::ChamberState& st = it->second;
          const bool inHit = hitStations.count({subdet, chamber.station()}) > 0;
          for (auto const& seg : chamber.segmentMatches) {
            float dx = st.ok ? seg.x - st.x : -999, dy = st.ok ? seg.y - st.y : -999;
            const bool live = st.ok && inHit;
            const bool xTested = subdet != MuonSubdetId::DT || seg.hasPhi();
            const double var = double(seg.xErr) * seg.xErr + (st.sigmaX > 0 ? double(st.sigmaX) * st.sigmaX : 0.);
            const float pull = st.ok && var > 0 ? dx / std::sqrt(var) : -999;
            bool pass[kNSets];
            pass[0] = live && sidmnano::insideWindow(noY, scale, subdet, seg, dx, dy);
            pass[1] = live && (sidmnano::insideWindow(noY, 1., subdet, seg, dx, dy) ||
                               (xTested && double(dx) * dx < 9. * var));
            pass[2] = live && sidmnano::insideWindow(withY, scale, subdet, seg, dx, dy);
            pass[3] = live && sidmnano::insideWindow(withY, 1., subdet, seg, dx, dy);
            for (int s = 0; s < kNSets; s++) {
              if (pass[s])
                chambers[s].insert(raw);
              sPass[s].push_back(pass[s]);
            }
            sDsa.push_back(i);
            sMu.push_back(j);
            sRaw.push_back(int(raw));
            sSub.push_back(subdet);
            sSt.push_back(chamber.station());
            sPhi.push_back(seg.hasPhi());
            sZed.push_back(seg.hasZed());
            sHit.push_back(inHit);
            sProp.push_back(st.ok);
            sDx.push_back(dx);
            sDy.push_back(dy);
            sSegXE.push_back(seg.xErr);
            sSegYE.push_back(seg.yErr);
            sTrkXE.push_back(st.sigmaX);
            sTrkYE.push_back(st.sigmaY);
            sPull.push_back(pull);
          }
        }
        for (int s = 0; s < kNSets; s++)
          shared[s].push_back(chambers[s].size());
      }
      for (int s = 0; s < kNSets; s++) {
        // as the producer's fillCounts(): (count, index) pairs sorted downwards, (-1, -1) for absent muons
        std::vector<std::pair<float, float>> m(5, std::make_pair(-1.0f, -1.0f));
        for (unsigned int j = 0; j < shared[s].size(); j++)
          m[j] = std::make_pair(float(shared[s][j]), float(j));
        std::sort(m.rbegin(), m.rend());
        for (int k = 0; k < 5; k++) {
          slotN[s][k].push_back(m[k].first);
          slotI[s][k].push_back(m[k].second);
        }
      }
    }
    std::vector<std::pair<std::string, std::vector<float>>> wCols;
    for (int s = 0; s < kNSets; s++)
      for (int k = 0; k < 5; k++) {
        wCols.emplace_back(kSetNames[s] + "_muonMatch" + std::to_string(k + 1), slotN[s][k]);
        wCols.emplace_back(kSetNames[s] + "_muonMatch" + std::to_string(k + 1) + "idx", slotI[s][k]);
      }
    auto seg = std::make_unique<nanoaod::FlatTable>(sDsa.size(), name_ + "Seg", false, false);
    seg->addColumn<int>("dsaIdx", sDsa, "index of the DSA track");
    seg->addColumn<int>("muIdx", sMu, "index of the muon in the Muon table (first five)");
    seg->addColumn<int>("rawId", sRaw, "chamber raw DetId");
    seg->addColumn<int>("subdet", sSub, "1 DT, 2 CSC");
    seg->addColumn<int>("station", sSt, "station");
    seg->addColumn<int>("hasPhi", sPhi, "segment has a phi projection");
    seg->addColumn<int>("hasZed", sZed, "segment has a z projection");
    seg->addColumn<int>("hitStation", sHit, "DSA hit pattern has valid hits of this subdetector and station");
    seg->addColumn<int>("propOk", sProp, "propagation of the DSA track to the chamber succeeded");
    seg->addColumn<float>("dx", sDx, "segment local x - propagated DSA local x (cm); -999 if the propagation failed");
    seg->addColumn<float>("dy", sDy, "segment local y - propagated DSA local y (cm)");
    seg->addColumn<float>("segXErr", sSegXE, "xErr of the segment match (cm)");
    seg->addColumn<float>("segYErr", sSegYE, "yErr of the segment match (cm)");
    seg->addColumn<float>("trkXErr", sTrkXE, "local x position error of the propagated DSA state (cm); -1 if none");
    seg->addColumn<float>("trkYErr", sTrkYE, "local y position error of the propagated DSA state (cm); -1 if none");
    seg->addColumn<float>("pullX", sPull, "dx / sqrt(segXErr^2 + trkXErr^2); -999 if not available");
    for (int s = 0; s < kNSets; s++)
      seg->addColumn<int>("pass" + kSetNames[s], sPass[s], "segment counts as shared in " + kSetNames[s]);
    iEvent.put(std::move(seg), "seg");
    return wCols;
  }
};

#include "FWCore/Framework/interface/MakerMacros.h"
DEFINE_FWK_MODULE(ArbitratedLinkTableProducer);
