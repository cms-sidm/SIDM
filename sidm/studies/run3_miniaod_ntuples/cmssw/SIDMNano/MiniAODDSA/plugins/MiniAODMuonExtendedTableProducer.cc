// Copy of PhysicsTools/NanoAOD/plugins/MuonExtendedTableProducer.cc (CMSSW_16_0_10) with the outer position
// rebuilt from the chamber matches of the PAT muon (rbOuterEta, rbOuterPhi), which MiniAOD keeps, next to the
// central outerEta/outerPhi that need the TrackExtra of the muon track, and the momentum direction at the outermost
// station (or tracker layer) with valid hits of that track found by propagation (gOuterEta, gOuterPhi).

// system include files
#include <memory>

// user include files
#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/global/EDProducer.h"

#include "FWCore/Framework/interface/Event.h"

#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"

#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/MuonReco/interface/MuonSelectors.h"
#include "DataFormats/PatCandidates/interface/Jet.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/PatCandidates/interface/PackedCandidate.h"

#include "TrackingTools/TransientTrack/interface/TransientTrackBuilder.h"
#include "TrackingTools/Records/interface/TransientTrackRecord.h"
#include "TrackingTools/IPTools/interface/IPTools.h"
#include "DataFormats/TrackReco/interface/Track.h"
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

class MiniAODMuonExtendedTableProducer : public edm::global::EDProducer<> {
public:
  explicit MiniAODMuonExtendedTableProducer(const edm::ParameterSet& iConfig)
      : name_(iConfig.getParameter<std::string>("name")),
        extension_(iConfig.getParameter<bool>("extension")),
        writeDiagnosticsV2_(iConfig.getParameter<bool>("writeDiagnosticsV2")),
        layout_(iConfig.getParameter<std::string>("layout")),
        definitionTag_(iConfig.getParameter<std::string>("definitionTag")),
        rhoTag_(consumes<double>(iConfig.getParameter<edm::InputTag>("rho"))),
        muonTag_(consumes<std::vector<pat::Muon>>(iConfig.getParameter<edm::InputTag>("muons"))),
        vtxTag_(consumes<reco::VertexCollection>(iConfig.getParameter<edm::InputTag>("primaryVertex"))),
        bsTag_(consumes<reco::BeamSpot>(iConfig.getParameter<edm::InputTag>("beamspot"))),
        jetTag_(consumes<std::vector<pat::Jet>>(iConfig.getParameter<edm::InputTag>("jets"))),
        jetFatTag_(consumes<std::vector<pat::Jet>>(iConfig.getParameter<edm::InputTag>("jetsFat"))),
        jetSubTag_(consumes<std::vector<pat::Jet>>(iConfig.getParameter<edm::InputTag>("jetsSub"))),
        transientTrackBuilderToken_(esConsumes(edm::ESInputTag("", "TransientTrackBuilder"))),
        geometryToken_(esConsumes()),
        fieldToken_(esConsumes()),
        propagatorToken_(esConsumes(edm::ESInputTag("", iConfig.getParameter<std::string>("propagator")))),
        muonLayersToken_(esConsumes()),
        trackerLayersToken_(esConsumes()) {
    if (layout_ != "full" && layout_ != "production")
      throw cms::Exception("Configuration") << "layout must be full or production";
    produces<nanoaod::FlatTable>();
  }

  ~MiniAODMuonExtendedTableProducer() override {};

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("rho")->setComment("input rho parameter");
    desc.add<edm::InputTag>("muons")->setComment("input muon collection");
    desc.add<edm::InputTag>("primaryVertex")->setComment("input primary vertex collection");
    desc.add<edm::InputTag>("beamspot")->setComment("input beamspot collection");
    desc.add<edm::InputTag>("jets")->setComment("input jet collection");
    desc.add<edm::InputTag>("jetsFat")->setComment("input fat jet collection");
    desc.add<edm::InputTag>("jetsSub")->setComment("input sub jet collection");
    desc.add<std::string>("name")->setComment("name of the muon nanoaod::FlatTable we are extending");
    desc.add<bool>("extension", false)->setComment("whether the table extends an existing one");
    desc.add<std::string>("propagator", "SteppingHelixPropagatorAlong")->setComment("propagator for gOuterEta/Phi");
    desc.add<std::string>("layout", "full")
        ->setComment("full: the central columns plus rbOuter*, gOuter*; production: outerEta/outerPhi hold the "
                     "propagated direction, no second jetIdx, counters");
    desc.add<std::string>("definitionTag", "unspecified")->setComment("identifier of the code, for the doc strings");
    desc.add<bool>("writeDiagnosticsV2", false)
        ->setComment("add the candidates for a measured outer direction (seg1_*, seg2_*, segA_*, segB_*, prop1_*, sa_*)");
    descriptions.add("miniAODMuonExtendedTable", desc);
  }

private:
  void produce(edm::StreamID, edm::Event&, edm::EventSetup const&) const override;

  float getPFIso(const pat::Muon& muon) const;
  int findMatchedJet(const reco::Candidate& lepton, const std::vector<pat::Jet>& jets) const;
  void fillLeptonJetVariables(const reco::Muon* mu,
                              const std::vector<pat::Jet>& jets,
                              const reco::Vertex& vertex,
                              const double rho,
                              std::vector<int>& jetIdx,
                              std::vector<float> relIso0p4,
                              std::vector<float>& jetPtRatio,
                              std::vector<float>& jetPtRel,
                              std::vector<int>& jetSelectedChargedMultiplicity) const;

  std::string name_;
  bool extension_;
  bool writeDiagnosticsV2_;
  std::string layout_;
  std::string definitionTag_;
  edm::EDGetTokenT<double> rhoTag_;
  edm::EDGetTokenT<std::vector<pat::Muon>> muonTag_;
  edm::EDGetTokenT<reco::VertexCollection> vtxTag_;
  edm::EDGetTokenT<reco::BeamSpot> bsTag_;
  edm::EDGetTokenT<std::vector<reco::Track>> generalTrackTag_;
  edm::EDGetTokenT<std::vector<pat::Jet>> jetTag_;
  edm::EDGetTokenT<std::vector<pat::Jet>> jetFatTag_;
  edm::EDGetTokenT<std::vector<pat::Jet>> jetSubTag_;
  edm::ESGetToken<TransientTrackBuilder, TransientTrackRecord> transientTrackBuilderToken_;
  edm::ESGetToken<GlobalTrackingGeometry, GlobalTrackingGeometryRecord> geometryToken_;
  edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> fieldToken_;
  edm::ESGetToken<Propagator, TrackingComponentsRecord> propagatorToken_;
  edm::ESGetToken<MuonDetLayerGeometry, MuonRecoGeometryRecord> muonLayersToken_;
  edm::ESGetToken<GeometricSearchTracker, TrackerRecoGeometryRecord> trackerLayersToken_;
};

void MiniAODMuonExtendedTableProducer::produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup& iSetup) const {
  const double& rho = iEvent.get(rhoTag_);
  edm::Handle<std::vector<pat::Muon>> muonHandle;
  iEvent.getByToken(muonTag_, muonHandle);
  const auto& muons = *muonHandle;
  const reco::VertexCollection& primaryVertices = iEvent.get(vtxTag_);
  const reco::BeamSpot& beamspots = iEvent.get(bsTag_);
  const std::vector<pat::Jet>& jets = iEvent.get(jetTag_);
  const std::vector<pat::Jet>& jetFat = iEvent.get(jetFatTag_);
  const std::vector<pat::Jet>& jetSub = iEvent.get(jetSubTag_);

  const auto& pv = primaryVertices.at(0);
  GlobalPoint primaryVertex(pv.x(), pv.y(), pv.z());

  const auto& bs = beamspots.position();
  GlobalPoint beamSpot(bs.x(), bs.y(), bs.z());
  reco::Vertex beamSpotVertex(beamspots.position(), beamspots.covariance3D());

  const TransientTrackBuilder& builder = iSetup.getData(transientTrackBuilderToken_);
  const GlobalTrackingGeometry& geometry = iSetup.getData(geometryToken_);
  const MagneticField* field = &iSetup.getData(fieldToken_);
  std::unique_ptr<Propagator> propagator(iSetup.getData(propagatorToken_).clone());
  const MuonDetLayerGeometry& muonLayers = iSetup.getData(muonLayersToken_);
  const GeometricSearchTracker& trackerLayers = iSetup.getData(trackerLayersToken_);

  unsigned int nMuons = muons.size();

  std::vector<float> idx, charge, trkPt, trkPtErr;
  std::vector<int> numberInnerHitsMissing;
  std::vector<float> relIso0p4;
  std::vector<float> jetPtRatio, jetPtRel;
  std::vector<int> jetIdx;
  std::vector<int> jetFatIdx, jetSubIdx;
  std::vector<int> jetSelectedChargedMultiplicity;

  std::vector<float> dzPV, dzPVErr, dxyPVTraj, dxyPVTrajErr, dxyPVSigned, dxyPVSignedErr, ip3DPVSigned, ip3DPVSignedErr;

  std::vector<float> trkNumPlanes, trkNumHits, trkNumDTHits, trkNumCSCHits, trkNumPixelHits(nMuons, -1),
      trkNumTrkLayers(nMuons, -1), normChi2;
  std::vector<float> outerEta(nMuons, -5), outerPhi(nMuons, -5);
  std::vector<float> rbOuterEta(nMuons, -5), rbOuterPhi(nMuons, -5);
  std::vector<float> gOuterEta(nMuons, -5), gOuterPhi(nMuons, -5);
  std::vector<int> gOuterSubdet(nMuons, 0);
  std::vector<uint8_t> nDupChamber(nMuons, 0);
  // diagnostics v2: outer-direction candidates
  std::vector<int> s1Sub(nMuons, 0), s1St(nMuons, 0), s2Sub(nMuons, 0), s2St(nMuons, 0), dStatus(nMuons, 0);
  std::vector<int> s1PosFrom(nMuons, 0), s2PosFrom(nMuons, 0);
  std::vector<float> s1X(nMuons, 0), s1Y(nMuons, 0), s1Z(nMuons, 0), s2X(nMuons, 0), s2Y(nMuons, 0), s2Z(nMuons, 0);
  std::vector<float> segAEta(nMuons, -5), segAPhi(nMuons, -5), segBEta(nMuons, -5), segBPhi(nMuons, -5);
  std::vector<float> prop1Eta(nMuons, -5), prop1Phi(nMuons, -5), saEta(nMuons, -5), saPhi(nMuons, -5);

  for (unsigned int i = 0; i < nMuons; i++) {
    const pat::Muon& muon = muons[i];
    const pat::MuonRef muonRef(muonHandle, i);

    reco::TrackRef trackRef;

    if (muon.isGlobalMuon()) {
      trackRef = muon.combinedMuon();
    } else if (muon.isStandAloneMuon()) {
      trackRef = muon.standAloneMuon();
    } else {
      trackRef = muon.tunePMuonBestTrack();
    }

    idx.push_back(i);

    const auto& track = trackRef.get();
    reco::TransientTrack transientTrack = builder.build(track);

    charge.push_back(muon.charge());

    trkPt.push_back(track->pt());
    trkPtErr.push_back(track->ptError());

    relIso0p4.push_back(getPFIso(muon));

    fillLeptonJetVariables(
        &muon, jets, pv, rho, jetIdx, relIso0p4, jetPtRatio, jetPtRel, jetSelectedChargedMultiplicity);

    const reco::Candidate* mu_cand = dynamic_cast<const reco::Candidate*>(&muon);
    jetFatIdx.push_back(findMatchedJet(*mu_cand, jetFat));
    jetSubIdx.push_back(findMatchedJet(*mu_cand, jetSub));

    numberInnerHitsMissing.push_back(!muon.innerTrack().isNull() ? muon.innerTrack()->hitPattern().numberOfLostHits(
                                                                       reco::HitPattern::MISSING_INNER_HITS)
                                                                 : 0);

    dzPV.push_back(track->dz(pv.position()));
    dzPVErr.push_back(std::hypot(track->dzError(), pv.zError()));
    TrajectoryStateClosestToPoint trajectoryPV = transientTrack.trajectoryStateClosestToPoint(primaryVertex);
    dxyPVTraj.push_back(trajectoryPV.perigeeParameters().transverseImpactParameter());
    dxyPVTrajErr.push_back(trajectoryPV.perigeeError().transverseImpactParameterError());
    GlobalVector muonRefTrackDir(muon.px(), muon.py(), muon.pz());
    dxyPVSigned.push_back(IPTools::signedTransverseImpactParameter(transientTrack, muonRefTrackDir, pv).second.value());
    dxyPVSignedErr.push_back(
        IPTools::signedTransverseImpactParameter(transientTrack, muonRefTrackDir, pv).second.error());

    ip3DPVSigned.push_back(
        IPTools::signedImpactParameter3D(transientTrack, muonRefTrackDir, beamSpotVertex).second.value());
    ip3DPVSignedErr.push_back(
        IPTools::signedImpactParameter3D(transientTrack, muonRefTrackDir, beamSpotVertex).second.error());

    trkNumPlanes.push_back(track->hitPattern().muonStationsWithValidHits());
    trkNumHits.push_back(track->hitPattern().numberOfValidMuonHits());
    trkNumDTHits.push_back(track->hitPattern().numberOfValidMuonDTHits());
    trkNumCSCHits.push_back(track->hitPattern().numberOfValidMuonCSCHits());

    normChi2.push_back(track->normalizedChi2());

    // Cannot get outer track for tracker muons
    if (track->extra().isNonnull() && track->extra().isAvailable() && track->outerOk()) {
      outerEta[i] = track->outerEta();
      outerPhi[i] = track->outerPhi();
    }
    // rebuilt from the chamber matches, for tracks with valid DT or CSC hits
    auto rb = sidmnano::outerPositionFromMatches(muon, track->hitPattern(), geometry);
    if (rb.station > 0) {
      rbOuterEta[i] = rb.eta;
      rbOuterPhi[i] = rb.phi;
    }
    FreeTrajectoryState trackFts = trajectoryStateTransform::initialFreeState(*track, field);
    auto g = sidmnano::outerDirection(*track, trackFts, *propagator, muonLayers, trackerLayers);
    if (writeDiagnosticsV2_) {
      // status bits: 1 no arbitrated segment, 2 one station only, 4 propagation to the seg1 chamber failed,
      // 8 no standalone track, 16 standalone direction failed
      int status = 0;
      auto stations = sidmnano::arbitratedStations(muon, geometry);
      if (stations.empty())
        status |= 1;
      else {
        auto const& a = stations[0];
        s1Sub[i] = a.subdet;
        s1St[i] = a.station;
        int flag1 = 0;
        GlobalPoint p1 = sidmnano::measuredPosition(a, trackFts, *propagator, geometry, flag1);
        s1X[i] = p1.x();
        s1Y[i] = p1.y();
        s1Z[i] = p1.z();
        s1PosFrom[i] = flag1;
        if (stations.size() > 1) {
          auto const& b = stations[1];
          s2Sub[i] = b.subdet;
          s2St[i] = b.station;
          int flag2 = 0;
          GlobalPoint p2 = sidmnano::measuredPosition(b, trackFts, *propagator, geometry, flag2);
          s2X[i] = p2.x();
          s2Y[i] = p2.y();
          s2Z[i] = p2.z();
          s2PosFrom[i] = flag2;
        } else
          status |= 2;
        const GeomDet* det = geometry.idToDet(a.chamber->id);
        auto st = sidmnano::propagateToChamber(trackFts, a.chamber->id, *propagator, geometry);
        if (st.ok) {
          TrajectoryStateOnSurface tsos = propagator->propagate(trackFts, det->surface());
          if (tsos.isValid()) {
            prop1Eta[i] = tsos.globalMomentum().eta();
            prop1Phi[i] = tsos.globalMomentum().phi();
          } else
            status |= 4;
        } else
          status |= 4;
        auto const& seg = *a.segment;
        bool dtZed = a.subdet == MuonSubdetId::DT && seg.hasZed();
        bool hasX = a.subdet == MuonSubdetId::CSC || seg.hasPhi();
        // A: bending slope from the segment; second slope from the segment for DT with a z projection, otherwise
        // from the propagated state at that chamber
        if (hasX && (dtZed || st.ok)) {
          GlobalVector v = sidmnano::localSlopesToGlobal(*det, seg.dXdZ, dtZed ? seg.dYdZ : st.dYdZ, a.pos);
          segAEta[i] = v.eta();
          segAPhi[i] = v.phi();
        }
        // B: both slopes from the segment where it has them
        bool hasY = a.subdet == MuonSubdetId::CSC || seg.hasZed();
        if (hasX && hasY) {
          GlobalVector v = sidmnano::localSlopesToGlobal(*det, seg.dXdZ, seg.dYdZ, a.pos);
          segBEta[i] = v.eta();
          segBPhi[i] = v.phi();
        }
      }
      reco::TrackRef sa = muon.standAloneMuon();
      if (sa.isNull())
        status |= 8;
      else {
        auto d = sidmnano::outerDirection(
            *sa, trajectoryStateTransform::initialFreeState(*sa, field), *propagator, muonLayers, trackerLayers);
        if (d.subdet != 0) {
          saEta[i] = d.eta;
          saPhi[i] = d.phi;
        } else
          status |= 16;
      }
      dStatus[i] = status;
    }
    {
      std::map<uint32_t, int> entries;
      for (auto const& chamber : muon.matches())
        if (chamber.detector() == MuonSubdetId::DT || chamber.detector() == MuonSubdetId::CSC)
          entries[chamber.id.rawId()]++;
      for (auto const& kv : entries)
        if (kv.second > 1)
          nDupChamber[i]++;
    }
    if (g.subdet != 0) {
      gOuterEta[i] = g.eta;
      gOuterPhi[i] = g.phi;
      gOuterSubdet[i] = g.subdet;
    }
  }

  auto tab = std::make_unique<nanoaod::FlatTable>(nMuons, name_, false, extension_);
  if (layout_ == "full") {
    tab->addColumn<float>("idx", idx, "EXOnanoAOD muon index");

    tab->addColumn<float>("trkPt", trkPt, "");
    tab->addColumn<float>("trkPtErr", trkPtErr, "");

    tab->addColumn<float>("relIso0p4", relIso0p4, "");
    tab->addColumn<float>("jetPtRatio", jetPtRatio, "");
    tab->addColumn<float>("jetPtRel", jetPtRel, "");
    tab->addColumn<int>("jetSelectedChargedMultiplicity", jetSelectedChargedMultiplicity, "");
    tab->addColumn<int>("jetIdx", jetIdx, "");
    tab->addColumn<int>("jetFatIdx", jetFatIdx, "");
    tab->addColumn<int>("jetSubIdx", jetSubIdx, "");

    tab->addColumn<int>("numberInnerHitsMissing", numberInnerHitsMissing, "");

    tab->addColumn<float>("dzPV", dzPV, "");
    tab->addColumn<float>("dzPVErr", dzPVErr, "");
    tab->addColumn<float>("dxyPVTraj", dxyPVTraj, "");
    tab->addColumn<float>("dxyPVTrajErr", dxyPVTrajErr, "");
    tab->addColumn<float>("dxyPVSigned", dxyPVSigned, "");
    tab->addColumn<float>("dxyPVSignedErr", dxyPVSignedErr, "");
    tab->addColumn<float>("ip3DPVSigned", ip3DPVSigned, "");
    tab->addColumn<float>("ip3DPVSignedErr", ip3DPVSignedErr, "");

    tab->addColumn<float>("trkNumPlanes", trkNumPlanes, "");
    tab->addColumn<float>("trkNumHits", trkNumHits, "");
    tab->addColumn<float>("trkNumDTHits", trkNumDTHits, "");
    tab->addColumn<float>("trkNumCSCHits", trkNumCSCHits, "");
    tab->addColumn<float>("normChi2", normChi2, "");
    tab->addColumn<float>("trkNumPixelHits", trkNumPixelHits, "");
    tab->addColumn<float>("trkNumTrkLayers", trkNumTrkLayers, "");

    tab->addColumn<float>("outerEta", outerEta, "");
    tab->addColumn<float>("outerPhi", outerPhi, "");
    tab->addColumn<float>("rbOuterEta",
                          rbOuterEta,
                          "eta of the propagated track at the matched chamber of the outermost station with valid "
                          "DT/CSC hits; -5 if none");
    tab->addColumn<float>("rbOuterPhi", rbOuterPhi, "phi of the same position; -5 if none");
    tab->addColumn<float>("gOuterEta",
                          gOuterEta,
                          "eta of the momentum of the propagated track at the outermost station (tracker layer) with "
                          "valid hits; -5 if none");
    tab->addColumn<float>("gOuterPhi", gOuterPhi, "phi of the same momentum; -5 if none");
    tab->addColumn<int>("gOuterSubdet", gOuterSubdet, "surface used: 1 DT, 2 CSC, 10+n tracker substructure n");
    tab->addColumn<uint8_t>("nDupChamber", nDupChamber, "DT/CSC chambers in more than one chamber match");
  } else {
    std::vector<uint8_t> outerStatus(nMuons);
    for (unsigned int i = 0; i < nMuons; i++)
      outerStatus[i] = gOuterSubdet[i] == 0 ? 1 : 0;
    tab->addColumn<float>("idx", idx, "muon index");
    tab->addColumn<float>("trkPt", trkPt, "");
    tab->addColumn<float>("trkPtErr", trkPtErr, "");
    tab->addColumn<float>("relIso0p4", relIso0p4, "");
    tab->addColumn<float>("jetPtRatio", jetPtRatio, "");
    tab->addColumn<float>("jetPtRel", jetPtRel, "");
    tab->addColumn<int>("jetSelectedChargedMultiplicity", jetSelectedChargedMultiplicity, "");
    tab->addColumn<int>("jetFatIdx", jetFatIdx, "");
    tab->addColumn<int>("jetSubIdx", jetSubIdx, "");
    tab->addColumn<int>("numberInnerHitsMissing", numberInnerHitsMissing, "");
    tab->addColumn<float>("dzPV", dzPV, "");
    tab->addColumn<float>("dzPVErr", dzPVErr, "");
    tab->addColumn<float>("dxyPVTraj", dxyPVTraj, "");
    tab->addColumn<float>("dxyPVTrajErr", dxyPVTrajErr, "");
    tab->addColumn<float>("dxyPVSigned", dxyPVSigned, "");
    tab->addColumn<float>("dxyPVSignedErr", dxyPVSignedErr, "");
    tab->addColumn<float>("ip3DPVSigned", ip3DPVSigned, "");
    tab->addColumn<float>("ip3DPVSignedErr", ip3DPVSignedErr, "");
    tab->addColumn<float>("trkNumPlanes", trkNumPlanes, "");
    tab->addColumn<float>("trkNumHits", trkNumHits, "");
    tab->addColumn<float>("trkNumDTHits", trkNumDTHits, "");
    tab->addColumn<float>("trkNumCSCHits", trkNumCSCHits, "");
    tab->addColumn<float>("normChi2", normChi2, "");
    tab->addColumn<float>("trkNumPixelHits", trkNumPixelHits, "");
    tab->addColumn<float>("trkNumTrkLayers", trkNumTrkLayers, "");
    tab->addColumn<float>("outerEta",
                          gOuterEta,
                          "eta of the momentum of the muon's track (global, else standalone, else tuneP) propagated "
                          "from its reference point to the outermost station (tracker layer) with valid hits "
                          "(" + definitionTag_ + "); -5 if none");
    tab->addColumn<float>("outerPhi", gOuterPhi, "phi of the same momentum; -5 if none");
    tab->addColumn<uint8_t>("outerStatus", outerStatus, "0: outer direction found, 1: none (propagation failed)");
    tab->addColumn<uint8_t>("nDupChamber",
                            nDupChamber,
                            "DT/CSC chambers that appear in more than one chamber match of this muon (each counts "
                            "once in the DSA shared-segment count)");
  }
  if (writeDiagnosticsV2_) {
    const std::string arb = "station holding an arbitrated (BestInStationByDR and BelongsToTrackByDR) segment match";
    tab->addColumn<int>("seg1_subdet", s1Sub, "outermost " + arb + ": subdetector (1 DT, 2 CSC; 0 none)");
    tab->addColumn<int>("seg1_station", s1St, "its station");
    tab->addColumn<float>("seg1_x", s1X, "global x of the segment (cm), measured coordinates only (seg1_posFrom)");
    tab->addColumn<float>("seg1_y", s1Y, "global y of the segment (cm)");
    tab->addColumn<float>("seg1_z", s1Z, "global z of the segment (cm)");
    tab->addColumn<int>("seg1_posFrom",
                        s1PosFrom,
                        "bits: 1 local x, 2 local y taken from the propagated track (DT segment without that "
                        "projection); 4 needed but propagation failed");
    tab->addColumn<int>("seg2_subdet", s2Sub, "next " + arb + " (another station): subdetector (0 none)");
    tab->addColumn<int>("seg2_station", s2St, "its station");
    tab->addColumn<float>("seg2_x", s2X, "global x of the segment (cm)");
    tab->addColumn<float>("seg2_y", s2Y, "global y of the segment (cm)");
    tab->addColumn<float>("seg2_z", s2Z, "global z of the segment (cm)");
    tab->addColumn<int>("seg2_posFrom", s2PosFrom, "as seg1_posFrom");
    tab->addColumn<float>("segA_eta",
                          segAEta,
                          "direction at seg1: segment dX/dZ; dY/dZ from the segment (DT with z projection) or from "
                          "the propagated track at that chamber; outward; -5 if not available");
    tab->addColumn<float>("segA_phi", segAPhi, "phi of the same");
    tab->addColumn<float>("segB_eta", segBEta, "direction at seg1 from both segment slopes; -5 if a projection is missing");
    tab->addColumn<float>("segB_phi", segBPhi, "phi of the same");
    tab->addColumn<float>("prop1_eta", prop1Eta, "momentum direction of the propagated track at the seg1 chamber; -5 if none");
    tab->addColumn<float>("prop1_phi", prop1Phi, "phi of the same");
    tab->addColumn<float>("sa_eta", saEta, "standalone track propagated to its outermost station; -5 if none");
    tab->addColumn<float>("sa_phi", saPhi, "phi of the same");
    tab->addColumn<int>("dirStatus",
                        dStatus,
                        "bits: 1 no arbitrated segment, 2 one station only, 4 propagation to seg1 failed, 8 no "
                        "standalone track, 16 standalone direction failed");
  }

  iEvent.put(std::move(tab));
}

float MiniAODMuonExtendedTableProducer::getPFIso(const pat::Muon& muon) const {
  return (muon.pfIsolationR04().sumChargedHadronPt +
          std::max(0.,
                   muon.pfIsolationR04().sumNeutralHadronEt + muon.pfIsolationR04().sumPhotonEt -
                       0.5 * muon.pfIsolationR04().sumPUPt)) /
         muon.pt();
}

template <typename T1, typename T2>
bool isSourceCandidatePtrMatch(const T1& lhs, const T2& rhs) {
  for (size_t lhsIndex = 0; lhsIndex < lhs.numberOfSourceCandidatePtrs(); ++lhsIndex) {
    auto lhsSourcePtr = lhs.sourceCandidatePtr(lhsIndex);
    for (size_t rhsIndex = 0; rhsIndex < rhs.numberOfSourceCandidatePtrs(); ++rhsIndex) {
      auto rhsSourcePtr = rhs.sourceCandidatePtr(rhsIndex);
      if (lhsSourcePtr == rhsSourcePtr) {
        return true;
      }
    }
  }

  return false;
}

int MiniAODMuonExtendedTableProducer::findMatchedJet(const reco::Candidate& lepton, const std::vector<pat::Jet>& jets) const {
  unsigned int nJets = jets.size();

  for (unsigned int i = 0; i < nJets; i++) {
    const pat::Jet& jet = jets[i];
    if (isSourceCandidatePtrMatch(lepton, jet)) {
      return i;
    }
  }

  return -1;
}

void MiniAODMuonExtendedTableProducer::fillLeptonJetVariables(const reco::Muon* mu,
                                                       const std::vector<pat::Jet>& jets,
                                                       const reco::Vertex& vertex,
                                                       const double rho,
                                                       std::vector<int>& jetIdx,
                                                       std::vector<float> relIso0p4,
                                                       std::vector<float>& jetPtRatio,
                                                       std::vector<float>& jetPtRel,
                                                       std::vector<int>& jetSelectedChargedMultiplicity) const {
  const reco::Candidate* cand = dynamic_cast<const reco::Candidate*>(mu);
  int matchedJetIdx = findMatchedJet(*cand, jets);

  jetIdx.push_back(matchedJetIdx);

  if (matchedJetIdx < 0) {
    float ptRatio = (1. / (1. + relIso0p4.back()));
    jetPtRatio.push_back(ptRatio);
    jetPtRel.push_back(0);
    jetSelectedChargedMultiplicity.push_back(0);
  } else {
    const pat::Jet& jet = jets[matchedJetIdx];
    auto rawJetP4 = jet.correctedP4("Uncorrected");
    auto leptonP4 = cand->p4();

    bool leptonEqualsJet = ((rawJetP4 - leptonP4).P() < 1e-4);

    if (leptonEqualsJet) {
      jetPtRatio.push_back(1);
      jetPtRel.push_back(0);
      jetSelectedChargedMultiplicity.push_back(0);
    } else {
      auto L1JetP4 = jet.correctedP4("L1FastJet");
      double L2L3JEC = jet.pt() / L1JetP4.pt();
      auto lepAwareJetP4 = (L1JetP4 - leptonP4) * L2L3JEC + leptonP4;

      float ptRatio = cand->pt() / lepAwareJetP4.pt();
      float ptRel = leptonP4.Vect().Cross((lepAwareJetP4 - leptonP4).Vect().Unit()).R();
      jetPtRatio.push_back(ptRatio);
      jetPtRel.push_back(ptRel);
      jetSelectedChargedMultiplicity.push_back(0);

      for (const auto& daughterPtr : jet.daughterPtrVector()) {
        const pat::PackedCandidate& daughter = *((const pat::PackedCandidate*)daughterPtr.get());

        if (daughter.charge() == 0 || daughter.fromPV() < 2 || reco::deltaR(daughter, *cand) > 0.4 ||
            !daughter.hasTrackDetails()) {
          continue;
        }

        auto daughterTrack = daughter.pseudoTrack();

        if (daughterTrack.pt() <= 1 || daughterTrack.hitPattern().numberOfValidHits() < 8 ||
            daughterTrack.hitPattern().numberOfValidPixelHits() < 2 || daughterTrack.normalizedChi2() >= 5 ||
            std::abs(daughterTrack.dz(vertex.position())) >= 17 ||
            std::abs(daughterTrack.dxy(vertex.position())) >= 0.2) {
          continue;
        }

        ++jetSelectedChargedMultiplicity.back();
      }
    }
  }
}

#include "FWCore/Framework/interface/MakerMacros.h"
//define this as a plug-in
DEFINE_FWK_MODULE(MiniAODMuonExtendedTableProducer);
