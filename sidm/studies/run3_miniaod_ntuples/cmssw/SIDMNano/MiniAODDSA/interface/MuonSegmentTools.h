#ifndef SIDMNano_MiniAODDSA_MuonSegmentTools_h
#define SIDMNano_MiniAODDSA_MuonSegmentTools_h

// Helpers shared by the MiniAOD DSA muon table and the extended PF muon table:
// segments of a track (from its hits or from the segment matches of a PAT muon),
// segment sharing with PAT muons, and the outer position rebuilt from chamber matches.

#include <cmath>
#include <set>
#include <utility>
#include <vector>

#include "DataFormats/DetId/interface/DetId.h"
#include "DataFormats/GeometryVector/interface/GlobalPoint.h"
#include "DataFormats/GeometryVector/interface/LocalPoint.h"
#include "DataFormats/MuonDetId/interface/MuonSubdetId.h"
#include "DataFormats/MuonReco/interface/MuonChamberMatch.h"
#include "DataFormats/MuonReco/interface/MuonSegmentMatch.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/TrackReco/interface/HitPattern.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "Geometry/CommonTopologies/interface/GlobalTrackingGeometry.h"

namespace sidmnano {

  struct Segment {
    uint32_t rawId;
    int subdet;  // MuonSubdetId::DT or MuonSubdetId::CSC
    float x, y;  // local position in the chamber
  };

  // Valid DT and CSC hits of a track, read through its TrackExtra. The caller decides whether the extra is usable.
  inline std::vector<Segment> segmentsFromHits(const reco::Track& track) {
    std::vector<Segment> segs;
    for (auto const& hit : track.recHits()) {
      if (!hit->isValid())
        continue;
      DetId id = hit->geographicalId();
      if (id.det() != DetId::Muon)
        continue;
      if (id.subdetId() != MuonSubdetId::DT && id.subdetId() != MuonSubdetId::CSC)
        continue;
      segs.push_back({id.rawId(), id.subdetId(), float(hit->localPosition().x()), float(hit->localPosition().y())});
    }
    return segs;
  }

  // (subdetector, station) pairs in which the hit pattern has valid DT or CSC hits
  inline std::set<std::pair<int, int>> stationsWithValidHits(const reco::HitPattern& hp) {
    std::set<std::pair<int, int>> out;
    for (int i = 0; i < hp.numberOfAllHits(reco::HitPattern::TRACK_HITS); ++i) {
      uint16_t p = hp.getHitPattern(reco::HitPattern::TRACK_HITS, i);
      if (!reco::HitPattern::validHitFilter(p))
        continue;
      if (reco::HitPattern::muonDTHitFilter(p))
        out.insert({MuonSubdetId::DT, reco::HitPattern::getMuonStation(p)});
      else if (reco::HitPattern::muonCSCHitFilter(p))
        out.insert({MuonSubdetId::CSC, reco::HitPattern::getMuonStation(p)});
    }
    return out;
  }

  enum class SegmentSelection { All = 1, Arbitrated = 2, ArbitratedInHitStations = 3 };

  inline bool isArbitrated(const reco::MuonSegmentMatch& s) {
    return s.isMask(reco::MuonSegmentMatch::BestInChamberByDR) && s.isMask(reco::MuonSegmentMatch::BelongsToTrackByDR);
  }

  // Segments of a track rebuilt from the DT and CSC segment matches of its PAT muon
  inline std::vector<Segment> segmentsFromMatches(const pat::Muon& muon,
                                                  SegmentSelection sel,
                                                  const std::set<std::pair<int, int>>& hitStations) {
    std::vector<Segment> segs;
    if (!muon.isMatchesValid())
      return segs;
    for (auto const& chamber : muon.matches()) {
      int subdet = chamber.detector();
      if (subdet != MuonSubdetId::DT && subdet != MuonSubdetId::CSC)
        continue;
      if (sel == SegmentSelection::ArbitratedInHitStations && !hitStations.count({subdet, chamber.station()}))
        continue;
      for (auto const& segment : chamber.segmentMatches) {
        if (sel != SegmentSelection::All && !isArbitrated(segment))
          continue;
        segs.push_back({chamber.id.rawId(), subdet, segment.x, segment.y});
      }
    }
    return segs;
  }

  inline std::pair<int, int> countSegments(const std::vector<Segment>& segs) {
    int nDT = 0, nCSC = 0;
    for (auto const& s : segs) {
      if (s.subdet == MuonSubdetId::DT)
        nDT++;
      else
        nCSC++;
    }
    return {nDT, nCSC};
  }

  // Number of DT and CSC segments shared with a PAT muon: a segment counts when the muon has a segment match in the
  // chamber with the same raw DetId at the same local x and y (the test of the central DSAMuonTableProducer)
  inline std::pair<int, int> sharedSegments(const pat::Muon& muon,
                                            const std::vector<Segment>& segs,
                                            float minPositionDiff = 1e-6) {
    int nDT = 0, nCSC = 0;
    for (auto const& s : segs) {
      for (auto const& chamber : muon.matches()) {
        if (chamber.id.rawId() != s.rawId)
          continue;
        for (auto const& segment : chamber.segmentMatches) {
          if (std::fabs(segment.x - s.x) < minPositionDiff && std::fabs(segment.y - s.y) < minPositionDiff) {
            if (s.subdet == MuonSubdetId::DT)
              nDT++;
            else
              nCSC++;
            break;
          }
        }
      }
    }
    return {nDT, nCSC};
  }

  struct OuterPosition {
    float eta = -999, phi = -999;
    int subdet = 0, station = 0;
  };

  // Global position of the propagated track at the matched chamber of the outermost station (highest station number;
  // DT before CSC on a tie) in which the hit pattern has valid hits. Among several matched chambers in that station,
  // the one holding an arbitrated segment is taken, else the one the track crosses deepest inside (smallest dist()).
  inline OuterPosition outerPositionFromMatches(const pat::Muon& muon,
                                                const reco::HitPattern& hp,
                                                const GlobalTrackingGeometry& geometry) {
    OuterPosition out;
    if (!muon.isMatchesValid())
      return out;
    auto stations = stationsWithValidHits(hp);
    if (stations.empty())
      return out;
    std::pair<int, int> outer{0, 0};
    for (auto const& st : stations) {
      if (st.second > outer.second || (st.second == outer.second && st.first == MuonSubdetId::DT))
        outer = st;
    }
    const reco::MuonChamberMatch* best = nullptr;
    bool bestArbitrated = false;
    for (auto const& chamber : muon.matches()) {
      if (chamber.detector() != outer.first || chamber.station() != outer.second)
        continue;
      bool arbitrated = false;
      for (auto const& segment : chamber.segmentMatches)
        arbitrated |= isArbitrated(segment);
      if (best == nullptr || (arbitrated && !bestArbitrated) ||
          (arbitrated == bestArbitrated && chamber.dist() < best->dist())) {
        best = &chamber;
        bestArbitrated = arbitrated;
      }
    }
    if (best == nullptr)
      return out;
    const GeomDet* det = geometry.idToDet(best->id);
    if (det == nullptr)
      return out;
    GlobalPoint pos = det->surface().toGlobal(LocalPoint(best->x, best->y, 0.));
    out.eta = pos.eta();
    out.phi = pos.phi();
    out.subdet = outer.first;
    out.station = outer.second;
    return out;
  }

}  // namespace sidmnano

#endif
