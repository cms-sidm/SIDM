// Per-pair debug of the DSA-DSA vertex fit of LLPNanoAOD's MuonVertexTableProducer (same fitter, same TTMD call),
// with the SequentialVertexFitter/KalmanVertexUpdator instrumentation of SVFDebug.h.
// mode "aod": reads displacedStandAloneMuons; writes every track (parameters + full covariance) and, per pair,
//             the fit with the stored covariance ("full") and with its diagonal only ("diag").
// mode "csv": EmptySource, one event; reads pairs (tag + 2 x [charge pt eta phi vx vy vz chi2 ndof cov15]) and fits them.
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cmath>
#include <limits>
#include <tuple>
#include <memory>
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/ESHandle.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "DataFormats/BeamSpot/interface/BeamSpot.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
#include "TrackingTools/TransientTrack/interface/TransientTrackBuilder.h"
#include "TrackingTools/Records/interface/TransientTrackRecord.h"
#include "TrackingTools/TransientTrack/interface/TransientTrack.h"
#include "RecoVertex/KalmanVertexFit/interface/KalmanVertexFitter.h"
#include "RecoVertex/VertexPrimitives/interface/TransientVertex.h"
#include "RecoVertex/VertexTools/interface/SVFDebug.h"
#include "TrackingTools/PatternTools/interface/TwoTrackMinimumDistance.h"
#include "TrackingTools/TrajectoryState/interface/FreeTrajectoryState.h"

class DsaVtxDebug : public edm::one::EDAnalyzer<> {
public:
  explicit DsaVtxDebug(const edm::ParameterSet&);
  void analyze(const edm::Event&, const edm::EventSetup&) override;
private:
  std::string mode_, inCsv_;
  edm::EDGetTokenT<std::vector<reco::Track>> dsaTok_;
  edm::EDGetTokenT<reco::BeamSpot> bsTok_;
  std::ofstream fp_, ft_;
  bool done_ = false, bsPrinted_ = false;
  struct FitVar { std::string name, cov; int shift3D; std::unique_ptr<KalmanVertexFitter> fitter; };
  std::vector<FitVar> fits_;
  void fitPair(const std::string& tag, const FitVar& fv, const reco::Track& t1, const reco::Track& t2,
               const TransientTrackBuilder& b, const MagneticField* mf);
};

// as getDistanceBetweenMuonTracks of MuonVertexTableProducer.cc
static std::tuple<float, float, GlobalPoint> ttmdDistance(const reco::Track& track1, const reco::Track& track2,
                                                         const MagneticField* mf) {
  TwoTrackMinimumDistance ttmd;
  FreeTrajectoryState fts1(GlobalPoint(track1.vx(), track1.vy(), track1.vz()),
                           GlobalVector(track1.px(), track1.py(), track1.pz()), track1.charge(), mf);
  FreeTrajectoryState fts2(GlobalPoint(track2.vx(), track2.vy(), track2.vz()),
                           GlobalVector(track2.px(), track2.py(), track2.pz()), track2.charge(), mf);
  bool status = ttmd.calculate(fts1, fts2);
  if (!status) return std::tuple<float, float, GlobalPoint>(-999.f, status, GlobalPoint(-999.f, -999.f, -999.f));
  return std::make_tuple(ttmd.distance(), status, ttmd.crossingPoint());
}

DsaVtxDebug::DsaVtxDebug(const edm::ParameterSet& p)
    : mode_(p.getParameter<std::string>("mode")),
      inCsv_(p.getParameter<std::string>("inCsv")) {
  for (const auto& f : p.getParameter<std::vector<edm::ParameterSet>>("fits")) {
    edm::ParameterSet ps;
    ps.addParameter<double>("maxDistance", f.getParameter<double>("maxDistance"));
    ps.addParameter<int>("maxNbrOfIterations", f.getParameter<int>("maxNbrOfIterations"));
    FitVar fv{f.getParameter<std::string>("name"), f.getParameter<std::string>("cov"), f.getParameter<int>("shift3D"),
              std::unique_ptr<KalmanVertexFitter>(new KalmanVertexFitter(ps, true))};
    fits_.push_back(std::move(fv));
  }
  if (mode_ == "aod") {
    dsaTok_ = consumes<std::vector<reco::Track>>(p.getParameter<edm::InputTag>("dsaMuons"));
    bsTok_ = consumes<reco::BeamSpot>(p.getParameter<edm::InputTag>("beamspot"));
    ft_.open(p.getParameter<std::string>("outTracks"));
    ft_ << "run\tlumi\tevent\tidx\tcharge\tpt\teta\tphi\tvx\tvy\tvz\tchi2\tndof"
        << "\tc00\tc01\tc02\tc03\tc04\tc11\tc12\tc13\tc14\tc22\tc23\tc24\tc33\tc34\tc44"
        << "\tptErr\tetaErr\tphiErr\tdxyErr\tdzErr\tnStations\tnDT\tnCSC\textra\tinX\tinY\tinZ\toutX\toutY\toutZ\n";
  }
  fp_.open(p.getParameter<std::string>("outPairs"));
  fp_ << "tag\tvariant\tvalid\tstored\treason\tnSteps\tsmoothedValid\tlinOutside\tlinX\tlinY\tlinZ"
      << "\tx\ty\tz\tchi2\tndof\tdca\tdcaStatus\tdcax\tdcay\tdcaz\tsteps\n";
  fp_ << std::setprecision(9);
  ft_ << std::setprecision(17);
}

void DsaVtxDebug::fitPair(const std::string& tag, const FitVar& fv, const reco::Track& t1, const reco::Track& t2,
                          const TransientTrackBuilder& b, const MagneticField* mf) {
  reco::TransientTrack tt1 = b.build(t1);
  reco::TransientTrack tt2 = b.build(t2);
  std::vector<reco::TransientTrack> v{tt1, tt2};
  svfdebug::begin();
  svfdebug::shift3D() = fv.shift3D;
  TransientVertex tv = fv.fitter->vertex(v);
  svfdebug::shift3D() = 0;
  svfdebug::Info d = svfdebug::info();
  auto dist = ttmdDistance(t1, t2, mf);
  bool stored = tv.isValid() && !(std::get<1>(dist) && std::get<0>(dist) > 15);
  const float nan = std::numeric_limits<float>::quiet_NaN();
  float x = nan, y = nan, z = nan, chi2 = nan, ndof = nan;
  if (tv.isValid()) {
    x = tv.position().x(); y = tv.position().y(); z = tv.position().z();
    chi2 = tv.totalChiSquared(); ndof = tv.degreesOfFreedom();
  } else if (!d.steps.empty()) {
    x = d.steps.back().x; y = d.steps.back().y; z = d.steps.back().z;
  }
  fp_ << tag << '\t' << tv.isValid() << '\t' << stored << '\t' << d.reason << '\t' << d.nSteps << '\t'
      << d.smoothedValid << '\t' << d.linOutside << '\t' << d.linX << '\t' << d.linY << '\t' << d.linZ << '\t'
      << x << '\t' << y << '\t' << z << '\t' << chi2 << '\t' << ndof << '\t' << std::get<0>(dist) << '\t'
      << std::get<1>(dist) << '\t' << std::get<2>(dist).x() << '\t' << std::get<2>(dist).y() << '\t'
      << std::get<2>(dist).z() << '\t';
  for (size_t k = 0; k < d.steps.size(); ++k) {
    const auto& s = d.steps[k];
    if (k) fp_ << ';';
    fp_ << s.status << ':' << s.updCode << ':' << s.shiftT << ':' << s.shift3 << ':' << s.x << ':' << s.y << ':' << s.z;
  }
  fp_ << '\n';
}

void DsaVtxDebug::analyze(const edm::Event& ev, const edm::EventSetup& es) {
  edm::ESHandle<MagneticField> mf;
  es.get<IdealMagneticFieldRecord>().get(mf);
  edm::ESHandle<TransientTrackBuilder> builder;
  es.get<TransientTrackRecord>().get("TransientTrackBuilder", builder);

  if (mode_ == "aod") {
    edm::Handle<std::vector<reco::Track>> h;
    ev.getByToken(dsaTok_, h);
    if (!bsPrinted_) {
      edm::Handle<reco::BeamSpot> bs;
      ev.getByToken(bsTok_, bs);
      reco::Vertex bsv(bs->position(), bs->covariance3D());
      std::cout << "DSAVTXDBG beamspot x0 " << bs->x0() << " y0 " << bs->y0() << " z0 " << bs->z0()
                << " zError(vertex) " << bsv.zError() << " sigmaZ " << bs->sigmaZ() << std::endl;
      bsPrinted_ = true;
    }
    std::ostringstream ide;
    ide << ev.id().run() << '\t' << ev.id().luminosityBlock() << '\t' << ev.id().event();
    for (size_t i = 0; i < h->size(); ++i) {
      const reco::Track& t = h->at(i);
      ft_ << ide.str() << '\t' << i << '\t' << t.charge() << '\t' << t.pt() << '\t' << t.eta() << '\t' << t.phi()
          << '\t' << t.vx() << '\t' << t.vy() << '\t' << t.vz() << '\t' << t.chi2() << '\t' << t.ndof();
      for (int a = 0; a < 5; ++a)
        for (int c = a; c < 5; ++c) ft_ << '\t' << t.covariance(a, c);
      ft_ << '\t' << t.ptError() << '\t' << t.etaError() << '\t' << t.phiError() << '\t' << t.dxyError() << '\t'
          << t.dzError() << '\t' << t.hitPattern().muonStationsWithValidHits() << '\t'
          << t.hitPattern().numberOfValidMuonDTHits() << '\t' << t.hitPattern().numberOfValidMuonCSCHits();
      bool ex = t.extra().isNonnull() && t.extra().isAvailable();
      ft_ << '\t' << ex;
      if (ex) ft_ << '\t' << t.innerPosition().x() << '\t' << t.innerPosition().y() << '\t' << t.innerPosition().z()
                  << '\t' << t.outerPosition().x() << '\t' << t.outerPosition().y() << '\t' << t.outerPosition().z();
      else ft_ << "\tnan\tnan\tnan\tnan\tnan\tnan";
      ft_ << '\n';
    }
    for (size_t i = 0; i < h->size(); ++i) {
      for (size_t j = i + 1; j < h->size(); ++j) {
        const reco::Track& t1 = h->at(i);
        const reco::Track& t2 = h->at(j);
        std::ostringstream tag;
        tag << ev.id().run() << ':' << ev.id().luminosityBlock() << ':' << ev.id().event() << ':' << i << ':' << j;
        reco::TrackBase::CovarianceMatrix c1, c2;
        for (int a = 0; a < 5; ++a) { c1(a, a) = t1.covariance(a, a); c2(a, a) = t2.covariance(a, a); }
        reco::Track d1(t1.chi2(), t1.ndof(), t1.referencePoint(), t1.momentum(), t1.charge(), c1);
        reco::Track d2(t2.chi2(), t2.ndof(), t2.referencePoint(), t2.momentum(), t2.charge(), c2);
        for (const auto& fv : fits_) {
          if (fv.cov == "diag") fitPair(tag.str() + "\t" + fv.name, fv, d1, d2, *builder, mf.product());
          else fitPair(tag.str() + "\t" + fv.name, fv, t1, t2, *builder, mf.product());
        }
      }
    }
  } else {
    if (done_) return;
    done_ = true;
    std::ifstream in(inCsv_);
    std::string line;
    long n = 0;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream is(line);
      std::string tag, variant;
      is >> tag >> variant;
      reco::Track tr[2];
      bool ok = true;
      for (int k = 0; k < 2; ++k) {
        double q, pt, eta, phi, vx, vy, vz, chi2, ndof, cv[15];
        is >> q >> pt >> eta >> phi >> vx >> vy >> vz >> chi2 >> ndof;
        for (int a = 0; a < 15; ++a) is >> cv[a];
        if (!is) { ok = false; break; }
        reco::TrackBase::CovarianceMatrix c;
        int m = 0;
        for (int a = 0; a < 5; ++a)
          for (int b = a; b < 5; ++b) c(a, b) = cv[m++];
        reco::TrackBase::Vector mom(pt * std::cos(phi), pt * std::sin(phi), pt * std::sinh(eta));
        tr[k] = reco::Track(chi2, ndof, reco::TrackBase::Point(vx, vy, vz), mom, int(q), c);
      }
      if (!ok) { std::cout << "DSAVTXDBG bad line " << n << std::endl; continue; }
      for (const auto& fv : fits_) fitPair(tag + "\t" + variant + "/" + fv.name, fv, tr[0], tr[1], *builder, mf.product());
      ++n;
    }
    std::cout << "DSAVTXDBG csv pairs fitted " << n << std::endl;
  }
}

DEFINE_FWK_MODULE(DsaVtxDebug);
