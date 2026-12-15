// Copy of PhysicsTools/NanoAOD/plugins/DSAMuonTableProducer.cc (CMSSW_16_0_10) that can run on MiniAOD.
// The central columns are kept with the central algorithm. Added, per DSA track:
//   ref_  segments and PAT-muon matches from the hits of the track's own TrackExtra (filled only when that extra is
//         available, i.e. on AOD), with the CSC segments counted correctly;
//   ex_   the same algorithm on the hits reached through the displaced PAT muon of the track, accepting its extra
//         only from slimmedDisplacedMuonTrackExtras (as on MiniAOD);
//   rb3_  segments rebuilt from the arbitrated segment matches of the displaced PAT muon in stations where the hit
//         pattern has valid DT or CSC hits (baseline of the displaced-muon proxy);
//   rb_outerEta/Phi  global position of the displaced PAT muon's track at its matched chamber of the outermost station;
//   G_    definition G, for every DSA track: segment counts from the hit pattern; a segment match of a PAT muon is
//         shared when the DSA track, propagated from its reference point to that chamber, passes within a window of
//         it, in a station where the DSA hit pattern has valid hits of that subdetector; G_outerEta/Phi: momentum
//         direction of the propagated track at the outermost station with valid hits;
//   and, with writeAux, an auxiliary table <name>Seg with one row per (DSA track, PAT muon, chamber with segment
//   matches, segment);
//   the class of the track (1 = S: standalone-only displaced PAT muon with stored hits; 2 = T: global or
//   tracker+standalone displaced PAT muon; 0 = N: anything else), the index and type of its displaced PAT muon,
//   the kinematics of that muon's tracker track, and the DT and CSC station counts of the hit pattern.
// The DSA track is linked to its displaced PAT muon by identical kinematics of the standalone track embedded in the
// PAT muon (pt, eta, phi, charge, chi2, ndof). Where the original reco::Muon is still reachable (AOD), the link
// through its outer-track reference is written as well (dispMuIdxRef) to check the kinematic link.
// The production layout also writes the timing of the linked displaced PAT muon (reco::MuonTime of DT and CSC
// combined, and of RPC), which MiniAOD keeps; the DSA track itself carries no time.

#include <memory>
#include <set>
#include <sstream>

#include "DataFormats/Math/interface/deltaR.h"

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"

#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/MuonReco/interface/MuonSelectors.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"

#include "TrackingTools/TransientTrack/interface/TransientTrackBuilder.h"
#include "TrackingTools/Records/interface/TransientTrackRecord.h"
#include "TrackingTools/IPTools/interface/IPTools.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackExtra.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "Geometry/Records/interface/GlobalTrackingGeometryRecord.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
#include "RecoMuon/Records/interface/MuonRecoGeometryRecord.h"
#include "RecoTracker/Record/interface/TrackerRecoGeometryRecord.h"
#include "TrackingTools/Records/interface/TrackingComponentsRecord.h"
#include "TrackingTools/TrajectoryState/interface/TrajectoryStateTransform.h"

#include "SIDMNano/MiniAODDSA/interface/MuonSegmentTools.h"
#include "SIDMNano/MiniAODDSA/interface/GeometricMatchTools.h"
#include "SIDMNano/MiniAODDSA/interface/DiagnosticsV2Tools.h"

namespace {
  // one set of segment columns: counts, five best PAT-muon matches, outer direction
  struct SegmentColumns {
    std::vector<float> nDT, nCSC, nSeg, outerEta, outerPhi;
    std::vector<float> match[5], matchIdx[5];

    void fill(const std::vector<sidmnano::Segment>* segs,
              const std::vector<pat::Muon>& patMuons,
              float minPositionDiff,
              float oEta = -999,
              float oPhi = -999) {
      std::vector<std::pair<float, float>> matches(5, std::make_pair(-1.0, -1.0));
      if (segs == nullptr) {
        nDT.push_back(-1);
        nCSC.push_back(-1);
        nSeg.push_back(-1);
      } else {
        auto [d, c] = sidmnano::countSegments(*segs);
        nDT.push_back(d);
        nCSC.push_back(c);
        nSeg.push_back(d + c);
        for (unsigned int j = 0; j < patMuons.size() && j < 5; j++) {
          auto [md, mc] = sidmnano::sharedSegments(patMuons[j], *segs, minPositionDiff);
          matches[j] = std::make_pair(md + mc, j);
        }
        std::sort(matches.rbegin(), matches.rend());
      }
      for (int k = 0; k < 5; k++) {
        match[k].push_back(matches[k].first);
        matchIdx[k].push_back(matches[k].second);
      }
      outerEta.push_back(oEta);
      outerPhi.push_back(oPhi);
    }

    // from the number of shared segments with each of the first five PAT muons (nullptr: not available)
    void fillCounts(int d, int c, const std::vector<int>* shared, float oEta = -999, float oPhi = -999) {
      std::vector<std::pair<float, float>> matches(5, std::make_pair(-1.0, -1.0));
      nDT.push_back(d);
      nCSC.push_back(c);
      nSeg.push_back(d < 0 ? -1 : d + c);
      if (shared != nullptr) {
        for (unsigned int j = 0; j < shared->size() && j < 5; j++)
          matches[j] = std::make_pair((*shared)[j], j);
        std::sort(matches.rbegin(), matches.rend());
      }
      for (int k = 0; k < 5; k++) {
        match[k].push_back(matches[k].first);
        matchIdx[k].push_back(matches[k].second);
      }
      outerEta.push_back(oEta);
      outerPhi.push_back(oPhi);
    }

    void addTo(nanoaod::FlatTable& tab, const std::string& prefix, bool withOuter, const std::string& doc) const {
      tab.addColumn<float>(prefix + "nDTSegments", nDT, "number of DT segments (" + doc + "); -1 if not available");
      tab.addColumn<float>(prefix + "nCSCSegments", nCSC, "number of CSC segments (" + doc + "); -1 if not available");
      tab.addColumn<float>(prefix + "nSegments", nSeg, "number of DT+CSC segments (" + doc + "); -1 if not available");
      for (int k = 0; k < 5; k++) {
        tab.addColumn<float>(prefix + "muonMatch" + std::to_string(k + 1), match[k], "segments shared with muon (" + doc + ")");
        tab.addColumn<float>(prefix + "muonMatch" + std::to_string(k + 1) + "idx", matchIdx[k], "index of that muon");
      }
      if (withOuter) {
        tab.addColumn<float>(prefix + "outerEta", outerEta, "outer eta (" + doc + "); -999 if not available");
        tab.addColumn<float>(prefix + "outerPhi", outerPhi, "outer phi (" + doc + "); -999 if not available");
      }
    }
  };

  bool sameTrack(const reco::Track& a, const reco::Track& b) {
    auto close = [](double x, double y) { return std::abs(x - y) <= 1e-9 * std::max(1.0, std::abs(x)); };
    return a.charge() == b.charge() && close(a.pt(), b.pt()) && close(a.eta(), b.eta()) && close(a.phi(), b.phi()) &&
           close(a.chi2(), b.chi2()) && close(a.ndof(), b.ndof());
  }
}  // namespace

class MiniAODDSAMuonTableProducer : public edm::global::EDProducer<> {
public:
  MiniAODDSAMuonTableProducer(const edm::ParameterSet& iConfig)
      : name_(iConfig.getParameter<std::string>("name")),
        extension_(iConfig.getParameter<bool>("extension")),
        dsaMuonTag_(consumes<std::vector<reco::Track>>(iConfig.getParameter<edm::InputTag>("dsaMuons"))),
        muonTag_(consumes<std::vector<pat::Muon>>(iConfig.getParameter<edm::InputTag>("muons"))),
        vtxTag_(consumes<reco::VertexCollection>(iConfig.getParameter<edm::InputTag>("primaryVertex"))),
        bsTag_(consumes<reco::BeamSpot>(iConfig.getParameter<edm::InputTag>("beamspot"))),
        transientTrackBuilderToken_(esConsumes(edm::ESInputTag("", "TransientTrackBuilder"))),
        geometryToken_(esConsumes()),
        fieldToken_(esConsumes()),
        propagatorToken_(esConsumes(edm::ESInputTag("", iConfig.getParameter<std::string>("propagator")))),
        muonLayersToken_(esConsumes()),
        trackerLayersToken_(esConsumes()),
        window_{float(iConfig.getParameter<double>("windowDTx")),
                float(iConfig.getParameter<double>("windowDTy")),
                float(iConfig.getParameter<double>("windowCSCx")),
                float(iConfig.getParameter<double>("windowCSCy")),
                iConfig.getParameter<bool>("requireHitStation")},
        cscCount_(iConfig.getParameter<std::string>("cscCount")),
        writeAux_(iConfig.getParameter<bool>("writeAux")),
        writeDiagnosticsV2_(iConfig.getParameter<bool>("writeDiagnosticsV2")),
        windowScalePt_(iConfig.getParameter<double>("windowScalePt")),
        layout_(iConfig.getParameter<std::string>("layout")),
        definitionTag_(iConfig.getParameter<std::string>("definitionTag")) {
    if (cscCount_ != "stations" && cscCount_ != "stationRings" && cscCount_ != "ceil6")
      throw cms::Exception("Configuration") << "cscCount must be stations, stationRings or ceil6";
    if (layout_ != "full" && layout_ != "production")
      throw cms::Exception("Configuration") << "layout must be full or production";
    if (windowScalePt_ < 0)
      throw cms::Exception("Configuration") << "windowScalePt must be >= 0";
    // optional: an empty tag reads nothing (UL MiniAOD has no displaced PAT muons)
    const auto dispTag = iConfig.getParameter<edm::InputTag>("displacedMuons");
    const auto extrasTag = iConfig.getParameter<edm::InputTag>("displacedMuonTrackExtras");
    if (!dispTag.label().empty())
      displacedMuonTag_ = consumes<std::vector<pat::Muon>>(dispTag);
    if (!extrasTag.label().empty())
      displacedExtrasTag_ = consumes<reco::TrackExtraCollection>(extrasTag);
    produces<nanoaod::FlatTable>();
    if (writeAux_)
      produces<nanoaod::FlatTable>("seg");
  }

  ~MiniAODDSAMuonTableProducer() override {}

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<std::string>("name")->setComment("name of the muon nanoaod::FlatTable");
    desc.add<bool>("extension", false)->setComment("whether the table extends an existing one");
    desc.add<edm::InputTag>("dsaMuons")->setComment("input displaced standalone muon collection");
    desc.add<edm::InputTag>("muons")->setComment("input muon collection (match indices refer to it)");
    desc.add<edm::InputTag>("displacedMuons")
        ->setComment("displaced PAT muons; empty: none read (no link: index -1, timing -999, NDof -1; ex_ and rb3_ not "
                     "available). Definition G does not use them");
    desc.add<edm::InputTag>("displacedMuonTrackExtras")
        ->setComment("TrackExtras stored with the displaced PAT muons; only extras of this product are used for ex_; "
                     "empty: none read");
    desc.add<edm::InputTag>("primaryVertex")->setComment("input primary vertex collection");
    desc.add<edm::InputTag>("beamspot")->setComment("input beamspot collection");
    desc.add<std::string>("propagator", "SteppingHelixPropagatorAlong")->setComment("propagator for definition G");
    desc.add<double>("windowDTx")->setComment("G: |dx| window for DT segments with a phi projection (cm)");
    desc.add<double>("windowDTy")->setComment("G: |dy| window for DT segments with a z projection (cm)");
    desc.add<double>("windowCSCx")->setComment("G: |dx| window for CSC segments (cm)");
    desc.add<double>("windowCSCy")->setComment("G: |dy| window for CSC segments (cm)");
    desc.add<bool>("requireHitStation", true)
        ->setComment("G: share only in stations where the DSA hit pattern has valid hits of that subdetector");
    desc.add<bool>("writeAux", true)->setComment("produce the auxiliary table <name>Seg (not registered otherwise)");
    desc.add<double>("windowScalePt", 0.)
        ->setComment("G: both window half-widths times max(1, windowScalePt / pT of the DSA muon); 0: fixed window "
                     "(definition G as frozen in 2da1fcd0); 20: its successor");
    desc.add<std::string>("layout", "full")
        ->setComment("full: the central columns and every set (ref_, ex_, rb3_, G_); production: the definition "
                     "under the standard names and the counters only");
    desc.add<std::string>("definitionTag", "unspecified")
        ->setComment("identifier of the code (e.g. the commit), written into the doc strings of the definition");
    desc.add<bool>("writeDiagnosticsV2", false)
        ->setComment("add the diagnostic columns for a successor of G (station hits, failed propagations, fallback "
                     "outer direction)");
    desc.add<std::string>("cscCount", "ceil6")->setComment("G: CSC segment count, stations | stationRings | ceil6");
    descriptions.add("MiniAODDSAMuonTable", desc);
  }

private:
  void produce(edm::StreamID, edm::Event&, edm::EventSetup const&) const override;

  bool passesDisplacedID(const reco::Track& dsaMuon) const;
  std::tuple<int, int> getMatches(const pat::Muon& muon,
                                  const reco::Track& dsaMuon,
                                  float minPositionDiff = 1e-6) const;
  std::tuple<int, int> getSegments(const reco::Track& dsaMuon) const;

  std::string name_;
  bool extension_;
  edm::EDGetTokenT<std::vector<reco::Track>> dsaMuonTag_;
  edm::EDGetTokenT<std::vector<pat::Muon>> muonTag_;
  edm::EDGetTokenT<std::vector<pat::Muon>> displacedMuonTag_;
  edm::EDGetTokenT<reco::TrackExtraCollection> displacedExtrasTag_;
  edm::EDGetTokenT<reco::VertexCollection> vtxTag_;
  edm::EDGetTokenT<reco::BeamSpot> bsTag_;
  edm::ESGetToken<TransientTrackBuilder, TransientTrackRecord> transientTrackBuilderToken_;
  edm::ESGetToken<GlobalTrackingGeometry, GlobalTrackingGeometryRecord> geometryToken_;
  edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> fieldToken_;
  edm::ESGetToken<Propagator, TrackingComponentsRecord> propagatorToken_;
  edm::ESGetToken<MuonDetLayerGeometry, MuonRecoGeometryRecord> muonLayersToken_;
  edm::ESGetToken<GeometricSearchTracker, TrackerRecoGeometryRecord> trackerLayersToken_;
  sidmnano::Window window_;
  std::string cscCount_;
  bool writeAux_;
  bool writeDiagnosticsV2_;
  double windowScalePt_;
  std::string layout_;
  std::string definitionTag_;
};

void MiniAODDSAMuonTableProducer::produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup& iSetup) const {
  float minPositionDiffForMatching = 1e-6;

  auto dsaHandle = iEvent.getHandle(dsaMuonTag_);
  const std::vector<reco::Track>& dsaMuons = *dsaHandle;
  const std::vector<pat::Muon>& patMuons = iEvent.get(muonTag_);
  static const std::vector<pat::Muon> noMuons;
  const std::vector<pat::Muon>& dispMuons =
      displacedMuonTag_.isUninitialized() ? noMuons : iEvent.get(displacedMuonTag_);
  const edm::ProductID displacedExtrasID =
      displacedExtrasTag_.isUninitialized() ? edm::ProductID() : iEvent.getHandle(displacedExtrasTag_).id();

  const reco::VertexCollection& primaryVertices = iEvent.get(vtxTag_);
  const auto& pv = primaryVertices.at(0);
  GlobalPoint primaryVertex(pv.x(), pv.y(), pv.z());

  const reco::BeamSpot& beamSpotInput = iEvent.get(bsTag_);
  const auto& bs = beamSpotInput.position();
  GlobalPoint beamSpot(bs.x(), bs.y(), bs.z());
  reco::Vertex beamSpotVertex(beamSpotInput.position(), beamSpotInput.covariance3D());

  const TransientTrackBuilder& builder = iSetup.getData(transientTrackBuilderToken_);
  const GlobalTrackingGeometry& geometry = iSetup.getData(geometryToken_);
  const MagneticField* field = &iSetup.getData(fieldToken_);
  // the stepping-helix propagator keeps internal state: one copy per call
  std::unique_ptr<Propagator> propagator(iSetup.getData(propagatorToken_).clone());
  const MuonDetLayerGeometry& muonLayers = iSetup.getData(muonLayersToken_);
  const GeometricSearchTracker& trackerLayers = iSetup.getData(trackerLayersToken_);

  unsigned int nDSAMuons = dsaMuons.size();
  unsigned int nMuons = patMuons.size();

  // link of the displaced PAT muons to the DSA tracks through the original reco::Muon (AOD only)
  std::vector<int> dispIdxByRef(nDSAMuons, -1);
  bool refLinkAvailable = true;
  for (unsigned int k = 0; k < dispMuons.size(); k++) {
    const auto& orig = dispMuons[k].originalObjectRef();
    if (orig.isNull() || !orig.isAvailable()) {
      refLinkAvailable = false;
      continue;
    }
    const reco::Muon* recoMu = dynamic_cast<const reco::Muon*>(orig.get());
    if (recoMu == nullptr)
      continue;
    reco::TrackRef sa = recoMu->outerTrack();
    if (sa.isNonnull() && sa.id() == dsaHandle.id() && sa.key() < nDSAMuons)
      dispIdxByRef[sa.key()] = k;
  }

  std::vector<float> idx, trkNumPlanes, trkNumHits, trkNumDTHits, trkNumCSCHits, outerEta, outerPhi;

  std::vector<float> dzPV, dzPVErr, dxyPVTraj, dxyPVTrajErr, dxyPVSigned, dxyPVSignedErr, ip3DPVSigned, ip3DPVSignedErr;

  std::vector<float> displacedId;
  std::vector<std::vector<float>> nMatchesPerMuon;
  std::vector<float> muonMatch1, muonMatch1idx, muonMatch2, muonMatch2idx, muonMatch3, muonMatch3idx, muonMatch4,
      muonMatch4idx, muonMatch5, muonMatch5idx;
  std::vector<float> muonDTMatch1, muonDTMatch1idx, muonDTMatch2, muonDTMatch2idx, muonDTMatch3, muonDTMatch3idx;
  std::vector<float> muonCSCMatch1, muonCSCMatch1idx, muonCSCMatch2, muonCSCMatch2idx, muonCSCMatch3, muonCSCMatch3idx;
  std::vector<float> nSegments, nDTSegments, nCSCSegments;

  SegmentColumns refCols, exCols, rb3Cols, gCols;
  std::vector<int> gNCSCStations, gNCSCStationRings, gNCSCCeil6, gOuterSubdet, gOuterStation;
  // diagnostics v2
  std::vector<int> dDTStationMask, dCSCHits[4], dNPropFailHitSt, dOuterStatus, dG2Subdet, dG2Station;
  std::vector<float> dG2Eta, dG2Phi;
  // counters kept in production
  std::vector<int> cOuterStatus, cNPropFailNear;
  // auxiliary table
  std::vector<int> aDsa, aMu, aRawId, aSubdet, aStation, aSeg, aHasPhi, aHasZed, aMask, aHitStation, aIsRef, aPropOk,
      aShared;
  std::vector<float> aDx, aDy, aSigX, aSigY, aSegXErr, aSegYErr, aDDXDZ, aDDYDZ;
  std::vector<float> refOuterPosEta, refOuterPosPhi, rbOuterEta, rbOuterPhi;
  std::vector<int> rbOuterSubdet, rbOuterStation;
  std::vector<int> dsaClass, dispMuIdx, dispMuIdxRef, dispMuNCand, dispMuType;
  std::vector<float> dispMuPt, dispMuTrkPt, dispMuTrkEta, dispMuTrkPhi;
  std::vector<int> nDTStations, nCSCStations;
  // timing of the linked displaced PAT muon: [0] DT and CSC combined, [1] RPC
  std::vector<float> tInOut[2], tInOutErr[2], tOutIn[2], tOutInErr[2];
  std::vector<int> tNDof[2];

  for (unsigned int i = 0; i < nDSAMuons; i++) {
    const reco::Track& dsaMuon = dsaMuons[i];
    idx.push_back(i);

    trkNumPlanes.push_back(dsaMuon.hitPattern().muonStationsWithValidHits());
    trkNumHits.push_back(dsaMuon.hitPattern().numberOfValidMuonHits());
    trkNumDTHits.push_back(dsaMuon.hitPattern().numberOfValidMuonDTHits());
    trkNumCSCHits.push_back(dsaMuon.hitPattern().numberOfValidMuonCSCHits());

    outerEta.push_back(dsaMuon.extra().isNonnull() && dsaMuon.extra().isAvailable() ? dsaMuon.outerEta() : -999);
    outerPhi.push_back(dsaMuon.extra().isNonnull() && dsaMuon.extra().isAvailable() ? dsaMuon.outerPhi() : -999);

    dzPV.push_back(dsaMuon.dz(pv.position()));
    dzPVErr.push_back(std::hypot(dsaMuon.dzError(), pv.zError()));
    reco::TransientTrack transientTrack = builder.build(dsaMuon);
    TrajectoryStateClosestToPoint trajectoryPV = transientTrack.trajectoryStateClosestToPoint(primaryVertex);
    dxyPVTraj.push_back(trajectoryPV.perigeeParameters().transverseImpactParameter());
    dxyPVTrajErr.push_back(trajectoryPV.perigeeError().transverseImpactParameterError());
    GlobalVector muonRefTrackDir(dsaMuon.px(), dsaMuon.py(), dsaMuon.pz());
    dxyPVSigned.push_back(IPTools::signedTransverseImpactParameter(transientTrack, muonRefTrackDir, pv).second.value());
    dxyPVSignedErr.push_back(
        IPTools::signedTransverseImpactParameter(transientTrack, muonRefTrackDir, pv).second.error());

    ip3DPVSigned.push_back(IPTools::signedImpactParameter3D(transientTrack, muonRefTrackDir, pv).second.value());
    ip3DPVSignedErr.push_back(IPTools::signedImpactParameter3D(transientTrack, muonRefTrackDir, pv).second.error());

    float passesDisplacedId = 0;
    if (passesDisplacedID(dsaMuon))
      passesDisplacedId = 1;
    displacedId.push_back(passesDisplacedId);

    // Assigning 5 best matches and corresponding muon indices
    std::vector<std::pair<float, float>> muonMatches(5, std::make_pair(-1.0, -1.0));
    std::vector<std::pair<float, float>> muonDTMatches(5, std::make_pair(-1.0, -1.0));
    std::vector<std::pair<float, float>> muonCSCMatches(5, std::make_pair(-1.0, -1.0));
    std::vector<float> nMuonMatches;
    std::vector<float> nMuonDTMatches;
    std::vector<float> nMuonCSCMatches;
    for (unsigned int j = 0; j < nMuons; j++) {
      if (j > 4)
        break;
      const pat::Muon& muon = patMuons[j];
      // Muon-DSA Matches Table
      auto [nDTMatches, nCSCMatches] = getMatches(muon, dsaMuon, minPositionDiffForMatching);
      int nMatches = nDTMatches + nCSCMatches;
      muonMatches[j] = std::make_pair(nMatches, j);
      muonDTMatches[j] = std::make_pair(nDTMatches, j);
      muonCSCMatches[j] = std::make_pair(nCSCMatches, j);
      nMuonMatches.push_back(nMatches);
      nMuonDTMatches.push_back(nDTMatches);
      nMuonCSCMatches.push_back(nCSCMatches);
    }
    nMatchesPerMuon.push_back(nMuonMatches);
    nMatchesPerMuon.push_back(nMuonDTMatches);
    nMatchesPerMuon.push_back(nMuonCSCMatches);
    std::sort(muonMatches.rbegin(), muonMatches.rend());
    std::sort(muonDTMatches.rbegin(), muonDTMatches.rend());
    std::sort(muonCSCMatches.rbegin(), muonCSCMatches.rend());
    muonMatch1.push_back(muonMatches[0].first);
    muonMatch1idx.push_back(muonMatches[0].second);
    muonMatch2.push_back(muonMatches[1].first);
    muonMatch2idx.push_back(muonMatches[1].second);
    muonMatch3.push_back(muonMatches[2].first);
    muonMatch3idx.push_back(muonMatches[2].second);
    muonMatch4.push_back(muonMatches[3].first);
    muonMatch4idx.push_back(muonMatches[3].second);
    muonMatch5.push_back(muonMatches[4].first);
    muonMatch5idx.push_back(muonMatches[4].second);

    muonDTMatch1.push_back(muonDTMatches[0].first);
    muonDTMatch1idx.push_back(muonDTMatches[0].second);
    muonDTMatch2.push_back(muonDTMatches[1].first);
    muonDTMatch2idx.push_back(muonDTMatches[1].second);
    muonDTMatch3.push_back(muonDTMatches[2].first);
    muonDTMatch3idx.push_back(muonDTMatches[2].second);
    muonCSCMatch1.push_back(muonCSCMatches[0].first);
    muonCSCMatch1idx.push_back(muonCSCMatches[0].second);
    muonCSCMatch2.push_back(muonCSCMatches[1].first);
    muonCSCMatch2idx.push_back(muonCSCMatches[1].second);
    muonCSCMatch3.push_back(muonCSCMatches[2].first);
    muonCSCMatch3idx.push_back(muonCSCMatches[2].second);

    auto [nDTSegments_, nCSCSegments_] = getSegments(dsaMuon);
    nSegments.push_back(nDTSegments_ + nCSCSegments_);
    nDTSegments.push_back(nDTSegments_);
    nCSCSegments.push_back(nCSCSegments_);

    // ---- ref_: hits of the track's own extra ----
    std::vector<sidmnano::Segment> refSegs;
    bool refAvailable = dsaMuon.extra().isNonnull() && dsaMuon.extra().isAvailable();
    if (refAvailable) {
      auto segs = sidmnano::segmentsFromHits(dsaMuon);
      refSegs = segs;
      refCols.fill(&segs, patMuons, minPositionDiffForMatching, dsaMuon.outerEta(), dsaMuon.outerPhi());
      refOuterPosEta.push_back(dsaMuon.outerPosition().eta());
      refOuterPosPhi.push_back(dsaMuon.outerPosition().phi());
    } else {
      refCols.fill(nullptr, patMuons, minPositionDiffForMatching);
      refOuterPosEta.push_back(-999);
      refOuterPosPhi.push_back(-999);
    }

    // ---- link to the displaced PAT muon ----
    int link = -1, nCand = 0;
    for (unsigned int k = 0; k < dispMuons.size(); k++) {
      reco::TrackRef sa = dispMuons[k].standAloneMuon();
      if (sa.isNonnull() && sameTrack(*sa, dsaMuon)) {
        if (nCand == 0)
          link = k;
        nCand++;
      }
    }
    dispMuIdx.push_back(link);
    dispMuNCand.push_back(nCand);
    dispMuIdxRef.push_back(refLinkAvailable ? dispIdxByRef[i] : -2);

    nDTStations.push_back(dsaMuon.hitPattern().dtStationsWithValidHits());
    nCSCStations.push_back(dsaMuon.hitPattern().cscStationsWithValidHits());

    int cls = 0;
    if (link >= 0) {
      const pat::Muon& dmu = dispMuons[link];
      dispMuType.push_back(dmu.type());
      dispMuPt.push_back(dmu.pt());
      const reco::MuonTime times[2] = {dmu.time(), dmu.rpcTime()};
      for (int t = 0; t < 2; t++) {
        tInOut[t].push_back(times[t].timeAtIpInOut);
        tInOutErr[t].push_back(times[t].timeAtIpInOutErr);
        tOutIn[t].push_back(times[t].timeAtIpOutIn);
        tOutInErr[t].push_back(times[t].timeAtIpOutInErr);
        tNDof[t].push_back(times[t].nDof);
      }
      if (dmu.innerTrack().isNonnull()) {
        dispMuTrkPt.push_back(dmu.innerTrack()->pt());
        dispMuTrkEta.push_back(dmu.innerTrack()->eta());
        dispMuTrkPhi.push_back(dmu.innerTrack()->phi());
      } else {
        dispMuTrkPt.push_back(-1);
        dispMuTrkEta.push_back(-999);
        dispMuTrkPhi.push_back(-999);
      }

      // ---- ex_: hits through the PAT muon, only from the stored displaced-muon extras ----
      reco::TrackRef sa = dmu.standAloneMuon();
      bool exOk = sa->extra().isNonnull() && sa->extra().id() == displacedExtrasID && sa->extra().isAvailable();
      if (exOk) {
        auto segs = sidmnano::segmentsFromHits(*sa);
        exCols.fill(&segs, patMuons, minPositionDiffForMatching, sa->outerEta(), sa->outerPhi());
      } else {
        exCols.fill(nullptr, patMuons, minPositionDiffForMatching);
      }
      bool standaloneOnly = dmu.isStandAloneMuon() && !dmu.isGlobalMuon() && !dmu.isTrackerMuon();
      if (standaloneOnly && exOk)
        cls = 1;
      else if (dmu.isGlobalMuon() || (dmu.isTrackerMuon() && dmu.isStandAloneMuon()))
        cls = 2;

      // ---- rb3: arbitrated segment matches of the PAT muon in stations with valid hits ----
      auto hitStations = sidmnano::stationsWithValidHits(dsaMuon.hitPattern());
      auto outer = sidmnano::outerPositionFromMatches(dmu, dsaMuon.hitPattern(), geometry);
      auto segs = sidmnano::segmentsFromMatches(dmu, sidmnano::SegmentSelection::ArbitratedInHitStations, hitStations);
      rb3Cols.fill(&segs, patMuons, minPositionDiffForMatching);
      rbOuterEta.push_back(outer.eta);
      rbOuterPhi.push_back(outer.phi);
      rbOuterSubdet.push_back(outer.subdet);
      rbOuterStation.push_back(outer.station);
    } else {
      dispMuType.push_back(0);
      dispMuPt.push_back(-1);
      dispMuTrkPt.push_back(-1);
      dispMuTrkEta.push_back(-999);
      dispMuTrkPhi.push_back(-999);
      for (int t = 0; t < 2; t++) {
        tInOut[t].push_back(-999);
        tInOutErr[t].push_back(-999);
        tOutIn[t].push_back(-999);
        tOutInErr[t].push_back(-999);
        tNDof[t].push_back(-1);
      }
      exCols.fill(nullptr, patMuons, minPositionDiffForMatching);
      rb3Cols.fill(nullptr, patMuons, minPositionDiffForMatching);
      rbOuterEta.push_back(-999);
      rbOuterPhi.push_back(-999);
      rbOuterSubdet.push_back(0);
      rbOuterStation.push_back(0);
    }
    dsaClass.push_back(cls);

    // ---- G: hit-pattern counts, propagation to the chambers of the PAT muons' segment matches ----
    auto hpc = sidmnano::hitPatternCounts(dsaMuon.hitPattern());
    int gCSC = cscCount_ == "stations" ? hpc.nCSCStations
               : cscCount_ == "stationRings" ? hpc.nCSCStationRings : hpc.nCSCCeil6;
    gNCSCStations.push_back(hpc.nCSCStations);
    gNCSCStationRings.push_back(hpc.nCSCStationRings);
    gNCSCCeil6.push_back(hpc.nCSCCeil6);
    FreeTrajectoryState fts = trajectoryStateTransform::initialFreeState(dsaMuon, field);
    auto hitStationsG = sidmnano::stationsWithValidHits(dsaMuon.hitPattern());
    std::map<uint32_t, sidmnano::ChamberState> chamberCache;
    std::vector<int> shared;
    const double wScale = sidmnano::windowScale(windowScalePt_, float(dsaMuon.pt()));
    std::set<uint32_t> failedNear;  // failed propagations, chambers of PAT muons within dR < 0.5, stations with hits
    for (unsigned int j = 0; j < nMuons && j < 5; j++) {
      std::set<uint32_t> sharedChambers;  // one count per chamber
      const bool nearPat = reco::deltaR(dsaMuon.eta(), dsaMuon.phi(), patMuons[j].eta(), patMuons[j].phi()) < 0.5;
      for (auto const& chamber : patMuons[j].matches()) {
        int subdet = chamber.detector();
        if ((subdet != MuonSubdetId::DT && subdet != MuonSubdetId::CSC) || chamber.segmentMatches.empty())
          continue;
        uint32_t raw = chamber.id.rawId();
        auto it = chamberCache.find(raw);
        if (it == chamberCache.end())
          it = chamberCache.emplace(raw, sidmnano::propagateToChamber(fts, chamber.id, *propagator, geometry)).first;
        const sidmnano::ChamberState& st = it->second;
        bool inHit = hitStationsG.count({subdet, chamber.station()}) > 0;
        if (nearPat && inHit && !st.ok)
          failedNear.insert(raw);
        bool chamberShared = false;
        for (unsigned int k = 0; k < chamber.segmentMatches.size(); k++) {
          auto const& seg = chamber.segmentMatches[k];
          float dx = st.ok ? seg.x - st.x : -999, dy = st.ok ? seg.y - st.y : -999;
          bool pass = st.ok && (inHit || !window_.requireHitStation) &&
                      sidmnano::insideWindow(window_, wScale, subdet, seg, dx, dy);
          chamberShared |= pass;
          int isRef = -1;
          if (refAvailable) {
            isRef = 0;
            for (auto const& r : refSegs)
              if (r.rawId == raw && std::fabs(seg.x - r.x) < minPositionDiffForMatching &&
                  std::fabs(seg.y - r.y) < minPositionDiffForMatching)
                isRef = 1;
          }
          if (!writeAux_)
            continue;
          aDsa.push_back(i);
          aMu.push_back(j);
          aRawId.push_back(int(raw));
          aSubdet.push_back(subdet);
          aStation.push_back(chamber.station());
          aSeg.push_back(k);
          aHasPhi.push_back(seg.hasPhi());
          aHasZed.push_back(seg.hasZed());
          aMask.push_back(int(seg.mask));
          aHitStation.push_back(inHit);
          aIsRef.push_back(isRef);
          aPropOk.push_back(st.ok);
          aShared.push_back(pass);
          aDx.push_back(dx);
          aDy.push_back(dy);
          aSigX.push_back(st.sigmaX);
          aSigY.push_back(st.sigmaY);
          aSegXErr.push_back(seg.xErr);
          aSegYErr.push_back(seg.yErr);
          aDDXDZ.push_back(st.ok ? seg.dXdZ - st.dXdZ : -999);
          aDDYDZ.push_back(st.ok ? seg.dYdZ - st.dYdZ : -999);
        }
        if (chamberShared)
          sharedChambers.insert(raw);
      }
      shared.push_back(sharedChambers.size());
    }
    auto gOuter = sidmnano::outerDirection(dsaMuon, fts, *propagator, muonLayers, trackerLayers);
    gCols.fillCounts(hpc.nDTStations, gCSC, &shared, gOuter.eta, gOuter.phi);
    gOuterSubdet.push_back(gOuter.subdet);
    cOuterStatus.push_back(gOuter.subdet == 0 ? 1 : 0);
    cNPropFailNear.push_back(failedNear.size());
    if (writeDiagnosticsV2_) {
      auto sh = sidmnano::stationHits(dsaMuon.hitPattern());
      dDTStationMask.push_back(sh.dtStationMask);
      for (int st = 0; st < 4; st++)
        dCSCHits[st].push_back(sh.cscHits[st]);
      int nFail = 0;
      for (auto const& [raw, st] : chamberCache) {
        if (st.ok)
          continue;
        DetId id(raw);
        int station = id.subdetId() == MuonSubdetId::DT ? DTChamberId(raw).station() : CSCDetId(raw).station();
        if (hitStationsG.count({id.subdetId(), station}))
          nFail++;
      }
      dNPropFailHitSt.push_back(nFail);
      dOuterStatus.push_back(gOuter.subdet == 0 ? 1 : 0);
      auto g2 = gOuter.subdet != 0
                    ? gOuter
                    : sidmnano::outerDirectionFallback(dsaMuon, fts, *propagator, muonLayers, trackerLayers);
      dG2Eta.push_back(g2.eta);
      dG2Phi.push_back(g2.phi);
      dG2Subdet.push_back(g2.subdet);
      dG2Station.push_back(g2.station);
    }
    gOuterStation.push_back(gOuter.station);
  }

  auto dsaMuonTab = std::make_unique<nanoaod::FlatTable>(dsaMuons.size(), name_, false, extension_);

  // doc strings of the definition, built from the configured parameters
  std::ostringstream w;
  w << "geometric definition (" << definitionTag_ << "): segment matches of the first five PAT "
    << "muons within |dx| < " << window_.dtX << " cm, |dy| < " << window_.dtY << " cm (DT; CSC " << window_.cscX
    << ", " << window_.cscY << " cm) of the DSA track propagated to the chamber, half-widths times max(1, "
    << windowScalePt_ << " GeV / pT), "
    << (window_.requireHitStation ? "in stations where the DSA track has valid hits of that subdetector"
                                  : "in any station")
    << "; one count per chamber";
  const std::string def = w.str();
  const std::string cnt = "segment count of the DSA track from its hit pattern (" + definitionTag_ + ")";
  const std::string cscDoc = cscCount_ == "stations"       ? "CSC stations with valid hits"
                             : cscCount_ == "stationRings" ? "distinct CSC (station, ring) with valid hits"
                                                           : "sum over CSC stations of ceil(valid hits / 6)";
  if (layout_ == "full") {
    dsaMuonTab->addColumn<float>("idx", idx, "");
    dsaMuonTab->addColumn<float>("trkNumPlanes", trkNumPlanes, "");
    dsaMuonTab->addColumn<float>("trkNumHits", trkNumHits, "");
    dsaMuonTab->addColumn<float>("trkNumDTHits", trkNumDTHits, "");
    dsaMuonTab->addColumn<float>("trkNumCSCHits", trkNumCSCHits, "");

    dsaMuonTab->addColumn<float>("outerEta", outerEta, "");
    dsaMuonTab->addColumn<float>("outerPhi", outerPhi, "");

    dsaMuonTab->addColumn<float>("dzPV", dzPV, "");
    dsaMuonTab->addColumn<float>("dzPVErr", dzPVErr, "");
    dsaMuonTab->addColumn<float>("dxyPVTraj", dxyPVTraj, "");
    dsaMuonTab->addColumn<float>("dxyPVTrajErr", dxyPVTrajErr, "");
    dsaMuonTab->addColumn<float>("dxyPVSigned", dxyPVSigned, "");
    dsaMuonTab->addColumn<float>("dxyPVSignedErr", dxyPVSignedErr, "");
    dsaMuonTab->addColumn<float>("ip3DPVSigned", ip3DPVSigned, "");
    dsaMuonTab->addColumn<float>("ip3DPVSignedErr", ip3DPVSignedErr, "");

    dsaMuonTab->addColumn<float>("displacedID", displacedId, "");

    dsaMuonTab->addColumn<float>("muonMatch1", muonMatch1, "");
    dsaMuonTab->addColumn<float>("muonMatch1idx", muonMatch1idx, "");
    dsaMuonTab->addColumn<float>("muonMatch2", muonMatch2, "");
    dsaMuonTab->addColumn<float>("muonMatch2idx", muonMatch2idx, "");
    dsaMuonTab->addColumn<float>("muonMatch3", muonMatch3, "");
    dsaMuonTab->addColumn<float>("muonMatch3idx", muonMatch3idx, "");
    dsaMuonTab->addColumn<float>("muonMatch4", muonMatch4, "");
    dsaMuonTab->addColumn<float>("muonMatch4idx", muonMatch4idx, "");
    dsaMuonTab->addColumn<float>("muonMatch5", muonMatch5, "");
    dsaMuonTab->addColumn<float>("muonMatch5idx", muonMatch5idx, "");

    dsaMuonTab->addColumn<float>("muonDTMatch1", muonDTMatch1, "");
    dsaMuonTab->addColumn<float>("muonDTMatch1idx", muonDTMatch1idx, "");
    dsaMuonTab->addColumn<float>("muonDTMatch2", muonDTMatch2, "");
    dsaMuonTab->addColumn<float>("muonDTMatch2idx", muonDTMatch2idx, "");
    dsaMuonTab->addColumn<float>("muonDTMatch3", muonDTMatch3, "");
    dsaMuonTab->addColumn<float>("muonDTMatch3idx", muonDTMatch3idx, "");

    dsaMuonTab->addColumn<float>("muonCSCMatch1", muonCSCMatch1, "");
    dsaMuonTab->addColumn<float>("muonCSCMatch1idx", muonCSCMatch1idx, "");
    dsaMuonTab->addColumn<float>("muonCSCMatch2", muonCSCMatch2, "");
    dsaMuonTab->addColumn<float>("muonCSCMatch2idx", muonCSCMatch2idx, "");
    dsaMuonTab->addColumn<float>("muonCSCMatch3", muonCSCMatch3, "");
    dsaMuonTab->addColumn<float>("muonCSCMatch3idx", muonCSCMatch3idx, "");

    dsaMuonTab->addColumn<float>("nSegments", nSegments, "");
    dsaMuonTab->addColumn<float>("nDTSegments", nDTSegments, "");
    dsaMuonTab->addColumn<float>("nCSCSegments", nCSCSegments, "");

    refCols.addTo(*dsaMuonTab, "ref_", true, "hits of the track's own extra");
    dsaMuonTab->addColumn<float>("ref_outerPosEta", refOuterPosEta, "eta of the outermost hit position (own extra)");
    dsaMuonTab->addColumn<float>("ref_outerPosPhi", refOuterPosPhi, "phi of the outermost hit position (own extra)");
    exCols.addTo(*dsaMuonTab, "ex_", true, "hits through the displaced PAT muon, stored extras only");
    rb3Cols.addTo(*dsaMuonTab, "rb3_", false, "arbitrated segment matches in stations with valid hits");
    gCols.addTo(*dsaMuonTab, "G_", true, def + "; CSC count: " + cscDoc);
    dsaMuonTab->addColumn<int>("G_nCSCStations", gNCSCStations, "CSC stations with valid hits");
    dsaMuonTab->addColumn<int>("G_nCSCStationRings", gNCSCStationRings, "distinct CSC (station, ring) with valid hits");
    dsaMuonTab->addColumn<int>("G_nCSCCeil6", gNCSCCeil6, "sum over CSC stations of ceil(valid hits / 6)");
    dsaMuonTab->addColumn<int>("G_outerSubdet", gOuterSubdet, "subdetector of the outer surface (1 DT, 2 CSC, 10+n tracker)");
    dsaMuonTab->addColumn<int>("G_outerStation", gOuterStation, "station (layer) of the outer surface");
  } else {
    // production: the columns valid on MiniAOD, the definition under the standard names, the counters
    dsaMuonTab->addColumn<float>("idx", idx, "index of the DSA muon");
    dsaMuonTab->addColumn<float>("trkNumPlanes", trkNumPlanes, "muon stations with valid hits");
    dsaMuonTab->addColumn<float>("trkNumHits", trkNumHits, "valid muon hits");
    dsaMuonTab->addColumn<float>("trkNumDTHits", trkNumDTHits, "valid DT hits");
    dsaMuonTab->addColumn<float>("trkNumCSCHits", trkNumCSCHits, "valid CSC hits");
    dsaMuonTab->addColumn<float>("dzPV", dzPV, "");
    dsaMuonTab->addColumn<float>("dzPVErr", dzPVErr, "");
    dsaMuonTab->addColumn<float>("dxyPVTraj", dxyPVTraj, "");
    dsaMuonTab->addColumn<float>("dxyPVTrajErr", dxyPVTrajErr, "");
    dsaMuonTab->addColumn<float>("dxyPVSigned", dxyPVSigned, "");
    dsaMuonTab->addColumn<float>("dxyPVSignedErr", dxyPVSignedErr, "");
    dsaMuonTab->addColumn<float>("ip3DPVSigned", ip3DPVSigned, "");
    dsaMuonTab->addColumn<float>("ip3DPVSignedErr", ip3DPVSignedErr, "");
    dsaMuonTab->addColumn<float>("displacedID", displacedId, "Muon POG displaced ID");
    dsaMuonTab->addColumn<float>("nDTSegments", gCols.nDT, "DT stations with valid hits; " + cnt);
    dsaMuonTab->addColumn<float>(
        "nCSCSegments", gCols.nCSC, cscDoc + "; " + cnt);
    dsaMuonTab->addColumn<float>("nSegments", gCols.nSeg, "nDTSegments + nCSCSegments; " + cnt);
    for (int k = 0; k < 5; k++) {
      std::string n = std::to_string(k + 1);
      dsaMuonTab->addColumn<float>("muonMatch" + n,
                                   gCols.match[k],
                                   "chambers shared with the PAT muon of slot " + n +
                                       " (slots sorted by count, then by PAT index, both downwards; -1 if fewer "
                                       "than " + n + " PAT muons), " + def);
      dsaMuonTab->addColumn<float>("muonMatch" + n + "idx", gCols.matchIdx[k], "Muon index of slot " + n + ", -1 if none");
    }
    dsaMuonTab->addColumn<float>("outerEta",
                                 gCols.outerEta,
                                 "eta of the momentum of the DSA track propagated to the outermost station layer with "
                                 "valid hits (" + definitionTag_ + "); -999 if the propagation failed");
    dsaMuonTab->addColumn<float>("outerPhi", gCols.outerPhi, "phi of the same momentum; -999 if the propagation failed");
    dsaMuonTab->addColumn<uint8_t>(
        "outerStatus", std::vector<uint8_t>(cOuterStatus.begin(), cOuterStatus.end()), "0: outer direction found, 1: propagation failed");
    dsaMuonTab->addColumn<uint8_t>("nPropFailNear",
                                   std::vector<uint8_t>(cNPropFailNear.begin(), cNPropFailNear.end()),
                                   "chambers with segment matches of the first five PAT muons within dR < 0.5, in "
                                   "stations with DSA hits, where the propagation of the DSA track failed (never shared)");
    const std::string tPrefix[2] = {"time", "rpcTime"}, tWhat[2] = {"DT and CSC combined", "RPC"};
    for (int t = 0; t < 2; t++) {
      const std::string& p = tPrefix[t];
      const std::string none = "; -999 if no displaced PAT muon is linked, 0 if " + p + "NDof is 0";
      dsaMuonTab->addColumn<float>(p + "AtIpInOut",
                                   tInOut[t],
                                   "time at the IP for a muon moving outwards, " + tWhat[t] +
                                       ", of the linked displaced PAT muon (ns)" + none);
      dsaMuonTab->addColumn<float>(p + "AtIpInOutErr", tInOutErr[t], "its uncertainty (ns)" + none);
      dsaMuonTab->addColumn<float>(p + "AtIpOutIn",
                                   tOutIn[t],
                                   "time at the IP for a muon moving inwards, " + tWhat[t] +
                                       ", of the linked displaced PAT muon (ns)" + none);
      dsaMuonTab->addColumn<float>(p + "AtIpOutInErr", tOutInErr[t], "its uncertainty (ns)" + none);
      dsaMuonTab->addColumn<int>(p + "NDof",
                                 tNDof[t],
                                 "number of measurements of the " + tWhat[t] +
                                     " time; -1 if no displaced PAT muon is linked");
    }
  }
  if (writeDiagnosticsV2_) {
    dsaMuonTab->addColumn<int>("dtStationMask", dDTStationMask, "bit s-1: DT station s has valid hits (hit pattern)");
    for (int st = 0; st < 4; st++)
      dsaMuonTab->addColumn<int>(
          "cscHitsSt" + std::to_string(st + 1), dCSCHits[st], "valid CSC hits in this station (hit pattern)");
    dsaMuonTab->addColumn<int>("nPropFailHitSt",
                               dNPropFailHitSt,
                               "G: chambers (of the first five PF muons' segment matches) in stations with DSA hits "
                               "whose propagation failed");
    if (layout_ == "full")  // production writes it in any case
      dsaMuonTab->addColumn<int>("outerStatus", dOuterStatus, "G_outer: 0 direction found, 1 failed");
    dsaMuonTab->addColumn<float>(
        "G2try_outerEta", dG2Eta, "G_outer, falling back to inner stations with hits when it fails; -999 if none");
    dsaMuonTab->addColumn<float>("G2try_outerPhi", dG2Phi, "phi of the same");
    dsaMuonTab->addColumn<int>("G2try_outerSubdet", dG2Subdet, "surface used (as G_outerSubdet)");
    dsaMuonTab->addColumn<int>("G2try_outerStation", dG2Station, "station of the surface used");
    if (layout_ == "full")
      dsaMuonTab->addColumn<int>("nPropFailNear",
                                 cNPropFailNear,
                                 "failed propagations to chambers of PAT muons within dR < 0.5, stations with hits");
  }
  if (layout_ == "full") {  // the displaced-PAT-muon link and the rb3 baseline: development only
    dsaMuonTab->addColumn<float>(
        "rb_outerEta", rbOuterEta, "eta of the propagated track at the matched chamber of the outermost station");
    dsaMuonTab->addColumn<float>(
        "rb_outerPhi", rbOuterPhi, "phi of the propagated track at the matched chamber of the outermost station");
    dsaMuonTab->addColumn<int>("rb_outerSubdet", rbOuterSubdet, "subdetector of that chamber (1 DT, 2 CSC)");
    dsaMuonTab->addColumn<int>("rb_outerStation", rbOuterStation, "station of that chamber");
    dsaMuonTab->addColumn<int>("cls", dsaClass, "1 = S, 2 = T, 0 = N");
    dsaMuonTab->addColumn<int>("dispMuIdx", dispMuIdx, "index of the displaced PAT muon (kinematic link), -1 if none");
    dsaMuonTab->addColumn<int>("dispMuNCand", dispMuNCand, "number of displaced PAT muons with identical kinematics");
    dsaMuonTab->addColumn<int>(
        "dispMuIdxRef", dispMuIdxRef, "index of the displaced PAT muon through references; -1 none, -2 unavailable");
    dsaMuonTab->addColumn<int>("dispMuType", dispMuType, "reco::Muon type bits of the displaced PAT muon");
    dsaMuonTab->addColumn<float>("dispMuPt", dispMuPt, "pt of the displaced PAT muon");
    dsaMuonTab->addColumn<float>("dispMuTrkPt", dispMuTrkPt, "pt of its tracker track, -1 if none");
    dsaMuonTab->addColumn<float>("dispMuTrkEta", dispMuTrkEta, "eta of its tracker track");
    dsaMuonTab->addColumn<float>("dispMuTrkPhi", dispMuTrkPhi, "phi of its tracker track");
    dsaMuonTab->addColumn<int>("nDTStations", nDTStations, "DT stations with valid hits");
    dsaMuonTab->addColumn<int>("nCSCStations", nCSCStations, "CSC stations with valid hits");
  }

  iEvent.put(std::move(dsaMuonTab));

  if (writeAux_) {
    auto segTab = std::make_unique<nanoaod::FlatTable>(aDsa.size(), name_ + "Seg", false, false);
    segTab->addColumn<int>("dsaIdx", aDsa, "index of the DSA muon");
    segTab->addColumn<int>("muIdx", aMu, "index of the PAT muon (first five)");
    segTab->addColumn<int>("rawId", aRawId, "chamber raw DetId");
    segTab->addColumn<int>("subdet", aSubdet, "1 DT, 2 CSC");
    segTab->addColumn<int>("station", aStation, "station");
    segTab->addColumn<int>("seg", aSeg, "index of the segment match in the chamber match");
    segTab->addColumn<float>("dx", aDx, "segment local x - propagated DSA local x (cm); -999 if propagation failed");
    segTab->addColumn<float>("dy", aDy, "segment local y - propagated DSA local y (cm)");
    segTab->addColumn<float>("sigX", aSigX, "propagated DSA local x uncertainty (cm)");
    segTab->addColumn<float>("sigY", aSigY, "propagated DSA local y uncertainty (cm)");
    segTab->addColumn<float>("segXErr", aSegXErr, "segment x uncertainty (cm)");
    segTab->addColumn<float>("segYErr", aSegYErr, "segment y uncertainty (cm)");
    segTab->addColumn<float>("dDXDZ", aDDXDZ, "segment dX/dZ - propagated dX/dZ");
    segTab->addColumn<float>("dDYDZ", aDDYDZ, "segment dY/dZ - propagated dY/dZ");
    segTab->addColumn<int>("hasPhi", aHasPhi, "segment has a phi projection");
    segTab->addColumn<int>("hasZed", aHasZed, "segment has a z projection");
    segTab->addColumn<int>("mask", aMask, "segment match mask bits");
    segTab->addColumn<int>("hitStation", aHitStation, "DSA hit pattern has valid hits of this subdetector and station");
    segTab->addColumn<int>("isRef", aIsRef, "segment is a hit of the DSA track (own extra); -1 if not available");
    segTab->addColumn<int>("propOk", aPropOk, "propagation to the chamber succeeded");
    segTab->addColumn<int>("shared", aShared, "counted as shared by G with the configured window");
    iEvent.put(std::move(segTab), "seg");
  }
}

bool MiniAODDSAMuonTableProducer::passesDisplacedID(const reco::Track& dsaMuon) const {
  // displaced muon Id as recommended by Muon POG
  float validHits = dsaMuon.hitPattern().numberOfValidMuonCSCHits() + dsaMuon.hitPattern().numberOfValidMuonDTHits();
  if (validHits > 12) {
    if (dsaMuon.hitPattern().numberOfValidMuonCSCHits() != 0 ||
        (dsaMuon.hitPattern().numberOfValidMuonCSCHits() == 0 && dsaMuon.hitPattern().numberOfValidMuonDTHits() > 18)) {
      if (dsaMuon.normalizedChi2() < 2.5) {
        if (dsaMuon.ptError() / dsaMuon.pt() < 1) {
          return true;
        }
      }
    }
  }
  return false;
}

// Returns number of DT and CSC segments of the DSA muon are associated to the PAT muon
std::tuple<int, int> MiniAODDSAMuonTableProducer::getMatches(const pat::Muon& muon,
                                                             const reco::Track& dsaMuon,
                                                             float minPositionDiff) const {
  int nMatchesDT = 0;
  int nMatchesCSC = 0;

  if (dsaMuon.extra().isNonnull() && dsaMuon.extra().isAvailable()) {
    for (auto& hit : dsaMuon.recHits()) {
      if (!hit->isValid())
        continue;
      DetId id = hit->geographicalId();
      if (id.det() != DetId::Muon)
        continue;

      if (id.subdetId() == MuonSubdetId::DT || id.subdetId() == MuonSubdetId::CSC) {
        for (auto& chamber : muon.matches()) {
          if (chamber.id.rawId() != id.rawId())
            continue;

          for (auto& segment : chamber.segmentMatches) {
            if (fabs(segment.x - hit->localPosition().x()) < minPositionDiff &&
                fabs(segment.y - hit->localPosition().y()) < minPositionDiff) {
              if (id.subdetId() == MuonSubdetId::DT)
                nMatchesDT++;
              else
                nMatchesCSC++;
              break;
            }
          }
        }
      }
    }
  }
  return {nMatchesDT, nMatchesCSC};
}

// central algorithm, kept as is (its CSC count tests the DT sub-detector)
std::tuple<int, int> MiniAODDSAMuonTableProducer::getSegments(const reco::Track& dsaMuon) const {
  int nHitsDT = 0;
  int nHitsCSC = 0;
  if (dsaMuon.extra().isNonnull() && dsaMuon.extra().isAvailable()) {
    for (auto& hit : dsaMuon.recHits()) {
      if (!hit->isValid())
        continue;
      DetId id = hit->geographicalId();
      if (id.det() != DetId::Muon)
        continue;
      if (id.subdetId() == MuonSubdetId::DT)
        nHitsDT++;
      if (id.subdetId() == MuonSubdetId::DT)
        nHitsCSC++;
    }
  }
  return {nHitsDT, nHitsCSC};
}

#include "FWCore/Framework/interface/MakerMacros.h"
DEFINE_FWK_MODULE(MiniAODDSAMuonTableProducer);
