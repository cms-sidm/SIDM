// Refits generated dark-photon muon pairs with different track choices (2018 AODSIM).
#include <fstream>
#include <cmath>
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/MuonReco/interface/MuonSelectors.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "DataFormats/HepMCCandidate/interface/GenParticle.h"
#include "DataFormats/Math/interface/deltaR.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
#include "TrackingTools/TransientTrack/interface/TransientTrackBuilder.h"
#include "TrackingTools/Records/interface/TransientTrackRecord.h"
#include "TrackingTools/TransientTrack/interface/TransientTrack.h"
#include "TrackingTools/TrajectoryState/interface/TrajectoryStateClosestToPoint.h"
#include "RecoVertex/KalmanVertexFit/interface/KalmanVertexFitter.h"
#include "RecoVertex/VertexPrimitives/interface/TransientVertex.h"

class PairRefitMini : public edm::one::EDAnalyzer<> {
public:
  explicit PairRefitMini(const edm::ParameterSet& p)
      : mu_(consumes<std::vector<pat::Muon>>(edm::InputTag("slimmedMuons"))),
        gen_(consumes<reco::GenParticleCollection>(edm::InputTag("prunedGenParticles"))),
        ttb_(esConsumes(edm::ESInputTag("", "TransientTrackBuilder"))),
        dsa_(consumes<reco::TrackCollection>(edm::InputTag("displacedStandAloneMuons"))),
        out_(p.getParameter<std::string>("out")), out2_(p.getParameter<std::string>("out") + ".dsa"), fitter_(true) {
    out2_ << "run lumi event lxy dr ptpf ptdsa glb rpf rdsa v_prod c_prod v_inner c_inner\n";
    out_ << "run lumi event lxy dr pt1 pt2 eta1 eta2 i1 i2";
    for (int k = 1; k < 3; ++k)
      out_ << " rpt" << k << " glb" << k << " sta" << k << " trk" << k << " pf" << k << " loose" << k << " muhits" << k
           << " pix" << k << " gchi" << k << " ichi" << k << " gpt" << k << " ipt" << k
           << " gd0" << k << " gd0e" << k << " gdz" << k << " gdze" << k << " id0" << k << " id0e" << k << " idz" << k << " idze" << k;
    out_ << " v_prod c_prod v_inner c_inner v_tunep c_tunep x_prod y_prod z_prod x_inner y_inner z_inner gx gy gz\n";
  }
  void analyze(const edm::Event& ev, const edm::EventSetup& es) override;
private:
  edm::EDGetTokenT<std::vector<pat::Muon>> mu_;
  edm::EDGetTokenT<reco::GenParticleCollection> gen_;
  edm::ESGetToken<TransientTrackBuilder, TransientTrackRecord> ttb_;
  edm::EDGetTokenT<reco::TrackCollection> dsa_;
  std::ofstream out_, out2_;
  KalmanVertexFitter fitter_;
};

// the choice of MuonVertexTableProducer.cc
static reco::TrackRef prodTrack(const pat::Muon& m) {
  if (m.isGlobalMuon()) return m.combinedMuon();
  if (m.isStandAloneMuon()) return m.standAloneMuon();
  return m.tunePMuonBestTrack();
}

void PairRefitMini::analyze(const edm::Event& ev, const edm::EventSetup& es) {
  const TransientTrackBuilder* b = &es.getData(ttb_);
  edm::Handle<std::vector<pat::Muon>> mus; ev.getByToken(mu_, mus);
  edm::Handle<reco::GenParticleCollection> gens; ev.getByToken(gen_, gens);
  edm::Handle<reco::TrackCollection> dsas; ev.getByToken(dsa_, dsas);
  auto ip = [&](const reco::TrackRef& t, const GlobalPoint& g, double* r) {
    for (int i = 0; i < 4; ++i) r[i] = NAN;
    if (t.isNull()) return;
    TrajectoryStateClosestToPoint s = b->build(*t).trajectoryStateClosestToPoint(g);
    if (!s.isValid() || !s.hasError()) return;
    r[0] = s.perigeeParameters().transverseImpactParameter(); r[1] = s.perigeeError().transverseImpactParameterError();
    r[2] = s.perigeeParameters().longitudinalImpactParameter(); r[3] = s.perigeeError().longitudinalImpactParameterError();
  };
  for (const auto& a : *gens) {
    if (std::abs(a.pdgId()) != 32) continue;
    const reco::Candidate* d[2] = {nullptr, nullptr};
    for (size_t i = 0; i < a.numberOfDaughters(); ++i) {
      if (a.daughter(i)->pdgId() == 13) d[0] = a.daughter(i);
      if (a.daughter(i)->pdgId() == -13) d[1] = a.daughter(i);
    }
    if (!d[0] || !d[1]) continue;
    const GlobalPoint g(d[0]->vx(), d[0]->vy(), d[0]->vz());
    int idx[2] = {-1, -1};
    for (int k = 0; k < 2; ++k) {
      double best = 0.05;
      for (size_t i = 0; i < mus->size(); ++i) {
        const auto& m = mus->at(i);
        if (m.charge() != d[k]->charge()) continue;
        double r = reco::deltaR(m, *d[k]);
        if (r < best) { best = r; idx[k] = i; }
      }
    }
    // pairs of one selected PF muon and one selected DSA muon, where the other generated muon has no selected PF muon
    auto sel = [&](int i) {
      if (i < 0) return false;
      const auto& m = mus->at(i);
      reco::TrackRef t = prodTrack(m);
      return m.isPFMuon() && muon::isLooseMuon(m) && m.pt() > 5 && std::abs(m.eta()) < 2.4 && t.isNonnull() &&
             t->hitPattern().numberOfValidMuonDTHits() + t->hitPattern().numberOfValidMuonCSCHits() > 3;
    };
    for (int k = 0; k < 2; ++k) {
      if (!sel(idx[k]) || (sel(idx[1 - k]) && idx[0] != idx[1])) continue;
      const reco::Track* s = nullptr; double best = 0.2;
      for (const auto& t : *dsas) {
        int dt = t.hitPattern().numberOfValidMuonDTHits(), csc = t.hitPattern().numberOfValidMuonCSCHits();
        if (t.charge() != d[1 - k]->charge() || t.pt() < 10 || std::abs(t.eta()) > 2.4 || dt + csc <= 12 ||
            (csc == 0 && dt <= 18) || t.normalizedChi2() >= 2.5 || t.ptError() / t.pt() >= 1) continue;
        double r = reco::deltaR(t, *d[1 - k]);
        if (r < best) { best = r; s = &t; }
      }
      if (!s) continue;
      const auto& m = mus->at(idx[k]);
      out2_ << ev.id().run() << ' ' << ev.id().luminosityBlock() << ' ' << ev.id().event() << ' ' << g.perp() << ' '
            << reco::deltaR(*d[0], *d[1]) << ' ' << d[k]->pt() << ' ' << d[1 - k]->pt() << ' ' << m.isGlobalMuon() << ' '
            << m.pt() << ' ' << s->pt();
      for (const reco::TrackRef& t : {prodTrack(m), m.innerTrack()}) {
        int ok = -1; double c = NAN;
        if (t.isNonnull()) {
          TransientVertex tv = fitter_.vertex(std::vector<reco::TransientTrack>{b->build(*t), b->build(*s)});
          ok = tv.isValid(); if (ok) c = tv.normalisedChiSquared();
        }
        out2_ << ' ' << ok << ' ' << c;
      }
      out2_ << '\n';
    }
    if (idx[0] < 0 || idx[1] < 0 || idx[0] == idx[1]) continue;
    out_ << ev.id().run() << ' ' << ev.id().luminosityBlock() << ' ' << ev.id().event() << ' ' << g.perp() << ' '
         << reco::deltaR(*d[0], *d[1]) << ' ' << d[0]->pt() << ' ' << d[1]->pt() << ' ' << d[0]->eta() << ' '
         << d[1]->eta() << ' ' << idx[0] << ' ' << idx[1];
    const pat::Muon* m[2] = {&mus->at(idx[0]), &mus->at(idx[1])};
    for (int k = 0; k < 2; ++k) {
      reco::TrackRef gt = m[k]->globalTrack(), it = m[k]->innerTrack(), pt = prodTrack(*m[k]);
      double G[4], I[4]; ip(gt, g, G); ip(it, g, I);
      out_ << ' ' << m[k]->pt() << ' ' << m[k]->isGlobalMuon() << ' ' << m[k]->isStandAloneMuon() << ' '
           << m[k]->isTrackerMuon() << ' ' << m[k]->isPFMuon() << ' ' << muon::isLooseMuon(*m[k]) << ' '
           << (pt.isNonnull() ? pt->hitPattern().numberOfValidMuonDTHits() + pt->hitPattern().numberOfValidMuonCSCHits() : -1)
           << ' ' << (it.isNonnull() ? it->hitPattern().numberOfValidPixelHits() : -1) << ' '
           << (gt.isNonnull() ? gt->normalizedChi2() : NAN) << ' ' << (it.isNonnull() ? it->normalizedChi2() : NAN) << ' '
           << (gt.isNonnull() ? gt->pt() : NAN) << ' ' << (it.isNonnull() ? it->pt() : NAN);
      for (double x : G) out_ << ' ' << x;
      for (double x : I) out_ << ' ' << x;
    }
    GlobalPoint pos[3];
    for (int v = 0; v < 3; ++v) {
      reco::TrackRef t[2];
      for (int k = 0; k < 2; ++k)
        t[k] = v == 0 ? prodTrack(*m[k]) : v == 1 ? m[k]->innerTrack() : m[k]->tunePMuonBestTrack();
      int ok = 0; double c = NAN; pos[v] = GlobalPoint(NAN, NAN, NAN);
      if (t[0].isNull() || t[1].isNull()) ok = -1;
      else {
        TransientVertex tv = fitter_.vertex(std::vector<reco::TransientTrack>{b->build(*t[0]), b->build(*t[1])});
        if (tv.isValid()) { ok = 1; c = tv.normalisedChiSquared(); pos[v] = tv.position(); }
      }
      out_ << ' ' << ok << ' ' << c;
    }
    for (int v = 0; v < 2; ++v) out_ << ' ' << pos[v].x() << ' ' << pos[v].y() << ' ' << pos[v].z();
    out_ << ' ' << g.x() << ' ' << g.y() << ' ' << g.z() << '\n';
  }
}
DEFINE_FWK_MODULE(PairRefitMini);
