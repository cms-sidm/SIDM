#ifndef SIDMNano_MiniAODDSA_GeometricMatchTools_h
#define SIDMNano_MiniAODDSA_GeometricMatchTools_h

// Definition G: segment counts from the hit pattern, segments shared with a PAT muon found by propagating the track
// to the chambers in which that muon has segment matches, and the direction of the track at its outermost station
// (or tracker layer) found by propagation. Needs only the track parameters and covariance, the hit pattern and the
// segment matches of the PAT muons, which MiniAOD keeps.

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <utility>

#include "DataFormats/MuonDetId/interface/CSCDetId.h"
#include "DataFormats/MuonDetId/interface/DTChamberId.h"
#include "DataFormats/MuonDetId/interface/MuonSubdetId.h"
#include "DataFormats/MuonReco/interface/MuonSegmentMatch.h"
#include "DataFormats/TrackReco/interface/HitPattern.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "Geometry/CommonTopologies/interface/GlobalTrackingGeometry.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "RecoMuon/DetLayers/interface/MuonDetLayerGeometry.h"
#include "RecoTracker/TkDetLayers/interface/GeometricSearchTracker.h"
#include "TrackingTools/GeomPropagators/interface/Propagator.h"
#include "TrackingTools/TrajectoryState/interface/FreeTrajectoryState.h"
#include "TrackingTools/TrajectoryState/interface/TrajectoryStateOnSurface.h"

namespace sidmnano {

  // ---- segment counts from the hit pattern ----
  struct HitPatternCounts {
    int nDTStations = 0;
    int nCSCStations = 0;      // (i) CSC stations with valid hits
    int nCSCStationRings = 0;  // (ii) distinct (station, ring) with valid CSC hits
    int nCSCCeil6 = 0;         // (iii) sum over stations of ceil(valid CSC hits / 6)
  };

  inline HitPatternCounts hitPatternCounts(const reco::HitPattern& hp) {
    HitPatternCounts c;
    std::set<int> dt, csc;
    std::set<std::pair<int, int>> cscRings;
    std::map<int, int> cscHits;
    for (int i = 0; i < hp.numberOfAllHits(reco::HitPattern::TRACK_HITS); ++i) {
      uint16_t p = hp.getHitPattern(reco::HitPattern::TRACK_HITS, i);
      if (!reco::HitPattern::validHitFilter(p))
        continue;
      if (reco::HitPattern::muonDTHitFilter(p))
        dt.insert(reco::HitPattern::getMuonStation(p));
      else if (reco::HitPattern::muonCSCHitFilter(p)) {
        int st = reco::HitPattern::getMuonStation(p);
        csc.insert(st);
        cscRings.insert({st, reco::HitPattern::getCSCRing(p)});
        cscHits[st]++;
      }
    }
    c.nDTStations = dt.size();
    c.nCSCStations = csc.size();
    c.nCSCStationRings = cscRings.size();
    for (auto const& [st, n] : cscHits)
      c.nCSCCeil6 += (n + 5) / 6;
    return c;
  }

  // ---- propagation of a track to a chamber ----
  struct ChamberState {
    bool ok = false;
    float x = 0, y = 0, sigmaX = -1, sigmaY = -1, dXdZ = 0, dYdZ = 0;
  };

  inline ChamberState propagateToChamber(const FreeTrajectoryState& fts,
                                         DetId chamber,
                                         const Propagator& propagator,
                                         const GlobalTrackingGeometry& geometry) {
    ChamberState s;
    const GeomDet* det = geometry.idToDet(chamber);
    if (det == nullptr)
      return s;
    TrajectoryStateOnSurface tsos = propagator.propagate(fts, det->surface());
    if (!tsos.isValid())
      return s;
    LocalPoint lp = tsos.localPosition();
    LocalVector ld = tsos.localDirection();
    s.ok = true;
    s.x = lp.x();
    s.y = lp.y();
    if (ld.z() != 0) {
      s.dXdZ = ld.x() / ld.z();
      s.dYdZ = ld.y() / ld.z();
    }
    if (tsos.hasError()) {
      LocalError le = tsos.localError().positionError();
      s.sigmaX = std::sqrt(le.xx());
      s.sigmaY = std::sqrt(le.yy());
    }
    return s;
  }

  // ---- shared-segment window ----
  struct Window {
    float dtX, dtY, cscX, cscY;  // |segment - propagated| local x, y (cm)
    bool requireHitStation;      // the track's hit pattern must have valid hits of that subdetector in that station
  };

  // Both half-widths are multiplied by scale (>= 1; exactly 1 for the fixed window). The comparison is strict and in
  // double precision; with scale 1 it gives the same result as comparing the floats. A DT segment without a phi (z)
  // projection is not tested in x (y) at any scale; CSC segments are tested in both.
  inline bool insideWindow(
      const Window& w, double scale, int subdet, const reco::MuonSegmentMatch& seg, float dx, float dy) {
    double ax = std::fabs(double(dx)), ay = std::fabs(double(dy));
    if (subdet == MuonSubdetId::DT)
      return (!seg.hasPhi() || ax < double(w.dtX) * scale) && (!seg.hasZed() || ay < double(w.dtY) * scale);
    return ax < double(w.cscX) * scale && ay < double(w.cscY) * scale;
  }

  // Window scale for a DSA muon of transverse momentum pt: max(1, scalePt / pt), 1 if scalePt <= 0. pt is passed as
  // the float stored in the DSAMuon_pt column.
  inline double windowScale(double scalePt, float pt) { return scalePt > 0 ? std::max(1.0, scalePt / double(pt)) : 1.0; }

  // ---- direction at the outermost station or tracker layer ----
  struct OuterDirection {
    float eta = -999, phi = -999;
    int subdet = 0, station = 0;  // muon subdetector (1 DT, 2 CSC) and station; tracker: 10 + substructure, layer
  };

  inline OuterDirection outerDirection(const reco::Track& track,
                                       const FreeTrajectoryState& fts,
                                       const Propagator& propagator,
                                       const MuonDetLayerGeometry& muonLayers,
                                       const GeometricSearchTracker& trackerLayers) {
    OuterDirection out;
    const reco::HitPattern& hp = track.hitPattern();
    int maxDT = 0, maxCSC = 0, cscRing = 0;
    uint16_t lastTracker = 0;
    for (int i = 0; i < hp.numberOfAllHits(reco::HitPattern::TRACK_HITS); ++i) {
      uint16_t p = hp.getHitPattern(reco::HitPattern::TRACK_HITS, i);
      if (!reco::HitPattern::validHitFilter(p))
        continue;
      if (reco::HitPattern::muonDTHitFilter(p))
        maxDT = std::max<int>(maxDT, reco::HitPattern::getMuonStation(p));
      else if (reco::HitPattern::muonCSCHitFilter(p)) {
        int st = reco::HitPattern::getMuonStation(p);
        if (st >= maxCSC) {
          maxCSC = st;
          cscRing = reco::HitPattern::getCSCRing(p);
        }
      } else if (reco::HitPattern::trackerHitFilter(p))
        lastTracker = p;
    }
    std::vector<std::pair<const DetLayer*, std::pair<int, int>>> layers;
    if (maxDT > 0)
      layers.push_back({muonLayers.idToLayer(DTChamberId(0, maxDT, 1)), {MuonSubdetId::DT, maxDT}});
    if (maxCSC > 0) {
      int endcap = fts.momentum().z() >= 0 ? 1 : 2;
      int ring = (maxCSC == 1) ? (cscRing >= 1 && cscRing <= 4 ? cscRing : 2) : 1;
      layers.push_back({muonLayers.idToLayer(CSCDetId(endcap, maxCSC, ring, 1, 0)), {MuonSubdetId::CSC, maxCSC}});
    }
    if (layers.empty() && lastTracker != 0) {
      unsigned int sub = reco::HitPattern::getSubStructure(lastTracker);
      unsigned int layer = reco::HitPattern::getLayer(lastTracker);
      bool pos = fts.momentum().z() >= 0;
      const DetLayer* dl = nullptr;
      auto pick = [layer](auto const& v) -> const DetLayer* { return layer >= 1 && layer <= v.size() ? v[layer - 1] : nullptr; };
      switch (sub) {
        case 1: dl = pick(trackerLayers.pixelBarrelLayers()); break;
        case 2: dl = pos ? pick(trackerLayers.posPixelForwardLayers()) : pick(trackerLayers.negPixelForwardLayers()); break;
        case 3: dl = pick(trackerLayers.tibLayers()); break;
        case 4: dl = pos ? pick(trackerLayers.posTidLayers()) : pick(trackerLayers.negTidLayers()); break;
        case 5: dl = pick(trackerLayers.tobLayers()); break;
        case 6: dl = pos ? pick(trackerLayers.posTecLayers()) : pick(trackerLayers.negTecLayers()); break;
        default: break;
      }
      if (dl != nullptr)
        layers.push_back({dl, {10 + int(sub), int(layer)}});
    }
    // the outermost of the candidate surfaces the track reaches
    float best = -1;
    for (auto const& [dl, tag] : layers) {
      if (dl == nullptr)
        continue;
      TrajectoryStateOnSurface tsos = propagator.propagate(fts, dl->surface());
      if (!tsos.isValid())
        continue;
      float dist = tsos.globalPosition().mag();
      if (dist > best) {
        best = dist;
        out.eta = tsos.globalMomentum().eta();
        out.phi = tsos.globalMomentum().phi();
        out.subdet = tag.first;
        out.station = tag.second;
      }
    }
    return out;
  }

}  // namespace sidmnano

#endif
