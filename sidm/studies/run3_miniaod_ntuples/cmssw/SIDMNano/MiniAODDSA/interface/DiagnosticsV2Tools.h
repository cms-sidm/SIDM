#ifndef SIDMNano_MiniAODDSA_DiagnosticsV2Tools_h
#define SIDMNano_MiniAODDSA_DiagnosticsV2Tools_h

// Ingredients for a successor of definition G (diagnostic columns, behind writeDiagnosticsV2): measured directions
// of a PAT muon at its outermost stations from its arbitrated segment matches, the hit-pattern inputs of an exact
// per-station segment count, and an outer direction that falls back to inner stations.

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <vector>

#include "DataFormats/GeometryVector/interface/GlobalPoint.h"
#include "DataFormats/GeometryVector/interface/GlobalVector.h"
#include "DataFormats/MuonDetId/interface/MuonSubdetId.h"
#include "DataFormats/MuonReco/interface/MuonSegmentMatch.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "SIDMNano/MiniAODDSA/interface/GeometricMatchTools.h"

namespace sidmnano {

  // the arbitration numberOfMatchedStations() uses by default (SegmentAndTrackArbitration, DataFormats/MuonReco)
  inline bool isStationArbitrated(const reco::MuonSegmentMatch& s) {
    return s.isMask(reco::MuonSegmentMatch::BestInStationByDR) && s.isMask(reco::MuonSegmentMatch::BelongsToTrackByDR);
  }

  struct StationSegment {
    int subdet = 0, station = 0;
    GlobalPoint pos;
    const reco::MuonChamberMatch* chamber = nullptr;
    const reco::MuonSegmentMatch* segment = nullptr;
  };

  // One arbitrated segment per (subdetector, station) of a PAT muon, ordered by decreasing distance of the segment
  // from the origin (outermost first). If a station has more than one (overlapping chambers), the outermost is kept.
  inline std::vector<StationSegment> arbitratedStations(const pat::Muon& muon, const GlobalTrackingGeometry& geometry) {
    std::map<std::pair<int, int>, StationSegment> best;
    if (!muon.isMatchesValid())
      return {};
    for (auto const& chamber : muon.matches()) {
      int subdet = chamber.detector();
      if (subdet != MuonSubdetId::DT && subdet != MuonSubdetId::CSC)
        continue;
      const GeomDet* det = geometry.idToDet(chamber.id);
      if (det == nullptr)
        continue;
      for (auto const& seg : chamber.segmentMatches) {
        if (!isStationArbitrated(seg))
          continue;
        GlobalPoint pos = det->surface().toGlobal(LocalPoint(seg.x, seg.y, 0.));
        auto key = std::make_pair(subdet, chamber.station());
        auto it = best.find(key);
        if (it == best.end() || pos.mag() > it->second.pos.mag())
          best[key] = StationSegment{subdet, chamber.station(), pos, &chamber, &seg};
      }
    }
    std::vector<StationSegment> out;
    for (auto const& kv : best)
      out.push_back(kv.second);
    std::sort(out.begin(), out.end(), [](auto const& a, auto const& b) { return a.pos.mag() > b.pos.mag(); });
    return out;
  }

  // Global position of a station's segment with only measured coordinates from the segment: a DT segment without a
  // z (phi) projection has no measured local y (x); that coordinate is taken from the track propagated to the
  // chamber. flag bits: 1 x from the propagation, 2 y from the propagation, 4 needed but the propagation failed
  // (the segment's unmeasured value is kept).
  inline GlobalPoint measuredPosition(const StationSegment& s,
                                      const FreeTrajectoryState& fts,
                                      const Propagator& propagator,
                                      const GlobalTrackingGeometry& geometry,
                                      int& flag) {
    flag = 0;
    bool needX = s.subdet == MuonSubdetId::DT && !s.segment->hasPhi();
    bool needY = s.subdet == MuonSubdetId::DT && !s.segment->hasZed();
    if (!needX && !needY)
      return s.pos;
    const GeomDet* det = geometry.idToDet(s.chamber->id);
    TrajectoryStateOnSurface tsos = det ? propagator.propagate(fts, det->surface()) : TrajectoryStateOnSurface();
    if (!tsos.isValid()) {
      flag = 4;
      return s.pos;
    }
    LocalPoint lp = tsos.localPosition();
    float x = needX ? lp.x() : s.segment->x, y = needY ? lp.y() : s.segment->y;
    flag = (needX ? 1 : 0) | (needY ? 2 : 0);
    return det->surface().toGlobal(LocalPoint(x, y, 0.));
  }

  // global direction from local slopes in a chamber, oriented away from the origin
  inline GlobalVector localSlopesToGlobal(const GeomDet& det, float dXdZ, float dYdZ, const GlobalPoint& at) {
    GlobalVector v = det.surface().toGlobal(LocalVector(dXdZ, dYdZ, 1.)).unit();
    GlobalVector r(at.x(), at.y(), at.z());
    return v.dot(r) < 0 ? -v : v;
  }

  // ---- hit-pattern inputs of a per-station segment count ----
  struct StationHits {
    int dtStationMask = 0;      // bit s-1 set when DT station s has valid hits
    int cscHits[4] = {0, 0, 0, 0};  // valid CSC hits per station 1-4
  };

  inline StationHits stationHits(const reco::HitPattern& hp) {
    StationHits h;
    for (int i = 0; i < hp.numberOfAllHits(reco::HitPattern::TRACK_HITS); ++i) {
      uint16_t p = hp.getHitPattern(reco::HitPattern::TRACK_HITS, i);
      if (!reco::HitPattern::validHitFilter(p))
        continue;
      int st = reco::HitPattern::getMuonStation(p);
      if (reco::HitPattern::muonDTHitFilter(p) && st >= 1 && st <= 4)
        h.dtStationMask |= 1 << (st - 1);
      else if (reco::HitPattern::muonCSCHitFilter(p) && st >= 1 && st <= 4)
        h.cscHits[st - 1]++;
    }
    return h;
  }

  // ---- outer direction with fallback to inner stations ----
  // The frozen outerDirection first; if it gives nothing, every (subdetector, station) with valid hits from the
  // outermost inwards (CSC before DT on a tie), the first reachable layer giving the direction.
  inline OuterDirection outerDirectionFallback(const reco::Track& track,
                                               const FreeTrajectoryState& fts,
                                               const Propagator& propagator,
                                               const MuonDetLayerGeometry& muonLayers,
                                               const GeometricSearchTracker& trackerLayers) {
    OuterDirection out = outerDirection(track, fts, propagator, muonLayers, trackerLayers);
    if (out.subdet != 0)
      return out;
    const reco::HitPattern& hp = track.hitPattern();
    std::map<std::pair<int, int>, int> rings;  // (station, subdet) -> CSC ring of a hit
    for (int i = 0; i < hp.numberOfAllHits(reco::HitPattern::TRACK_HITS); ++i) {
      uint16_t p = hp.getHitPattern(reco::HitPattern::TRACK_HITS, i);
      if (!reco::HitPattern::validHitFilter(p))
        continue;
      int st = reco::HitPattern::getMuonStation(p);
      if (reco::HitPattern::muonDTHitFilter(p))
        rings[{st, MuonSubdetId::DT}] = 0;
      else if (reco::HitPattern::muonCSCHitFilter(p))
        rings[{st, MuonSubdetId::CSC}] = reco::HitPattern::getCSCRing(p);
    }
    for (auto it = rings.rbegin(); it != rings.rend(); ++it) {
      int st = it->first.first, sub = it->first.second;
      const DetLayer* dl = nullptr;
      if (sub == MuonSubdetId::DT)
        dl = muonLayers.idToLayer(DTChamberId(0, st, 1));
      else {
        int endcap = fts.momentum().z() >= 0 ? 1 : 2;
        int ring = (st == 1) ? (it->second >= 1 && it->second <= 4 ? it->second : 2) : 1;
        dl = muonLayers.idToLayer(CSCDetId(endcap, st, ring, 1, 0));
      }
      if (dl == nullptr)
        continue;
      TrajectoryStateOnSurface tsos = propagator.propagate(fts, dl->surface());
      if (!tsos.isValid())
        continue;
      out.eta = tsos.globalMomentum().eta();
      out.phi = tsos.globalMomentum().phi();
      out.subdet = sub;
      out.station = st;
      return out;
    }
    return out;
  }

}  // namespace sidmnano

#endif
