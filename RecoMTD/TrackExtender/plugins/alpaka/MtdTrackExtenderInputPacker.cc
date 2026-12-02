#include <algorithm>
#include <cmath>

#include "DataFormats/ForwardDetId/interface/ETLDetId.h"
#include "DataFormats/ForwardDetId/interface/MTDDetId.h"
#include "DataFormats/GeometryVector/interface/GlobalPoint.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "Geometry/CommonTopologies/interface/GlobalTrackingGeometry.h"
#include "HeterogeneousCore/AlpakaInterface/interface/host.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "RecoMTD/DetLayers/interface/MTDDetLayerGeometry.h"
#include "MtdTrackExtenderInputPacker.h"
#include "TrackingTools/DetLayers/interface/BarrelDetLayer.h"
#include "TrackingTools/DetLayers/interface/DetRod.h"
#include "TrackingTools/DetLayers/interface/PhiBorderFinder.h"

namespace ALPAKA_ACCELERATOR_NAMESPACE::mtdtrackextender {

  using ::mtdtrackextender::CellGrid;
  using ::mtdtrackextender::kNLayers;
  using ::mtdtrackextender::Vector15f;

  MtdTrackExtenderInputPacker::MtdTrackExtenderInputPacker(MatchParams const& cuts) : params_(cuts) {}

  void MtdTrackExtenderInputPacker::setBtlNavigation(MTDDetLayerGeometry const& layers) {
    auto const* btlLayer = static_cast<BarrelDetLayer const*>(layers.allBTLLayers().front());
    auto const& rods = btlLayer->components();
    int32_t const nRods = rods.size();
    int32_t nModules = 0;
    for (auto const* rod : rods)
      nModules += rod->basicComponents().size();
    btlRods_.emplace(cms::alpakatools::host(), nRods);
    btlModules_.emplace(cms::alpakatools::host(), nModules);
    btlModuleIndex_.clear();
    auto fillPlane = [](auto& view, int32_t i, Surface const& surf) {
      auto row = view[i];
      auto const& p = surf.position();
      auto const& r = surf.rotation();
      row.px() = p.x();
      row.py() = p.y();
      row.pz() = p.z();
      row.axX() = r.xx();
      row.axY() = r.xy();
      row.axZ() = r.xz();
      row.ayX() = r.yx();
      row.ayY() = r.yy();
      row.ayZ() = r.yz();
      row.nX() = r.zx();
      row.nY() = r.zy();
      row.nZ() = r.zz();
      row.halfX() = 0.5f * surf.bounds().width();
      row.halfY() = 0.5f * surf.bounds().length();
    };
    auto rodView = btlRods_->view();
    auto modView = btlModules_->view();
    int32_t m = 0;
    for (int32_t r = 0; r < nRods; ++r) {
      fillPlane(rodView, r, rods[r]->surface());
      auto rv = rodView[r];
      auto const dets = rods[r]->basicComponents();
      rv.first() = m;
      rv.count() = dets.size();
      for (auto const* det : dets) {
        fillPlane(modView, m, det->surface());
        auto mv = modView[m];
        mv.first() = r;
        mv.count() = 0;
        mv.border() = 0.f;
        btlModuleIndex_[det->geographicalId().rawId()] = m;
        ++m;
      }
    }
    auto const& cyl = btlLayer->specificSurface();
    params_.layerRef[0] = cyl.radius();
    params_.btlHalfLength = 0.5f * cyl.bounds().length();
    params_.btlHalfThickness = 0.5f * cyl.bounds().thickness();
    params_.btlNRods = nRods;
    params_.btlRodPhiStep = 2. * M_PI / nRods;
    params_.btlRodPhiOffset = rods.front()->position().phi() - 0.5 * params_.btlRodPhiStep;
    std::vector<DetRod const*> detRods;
    detRods.reserve(rods.size());
    for (auto const* rod : rods)
      detRods.push_back(static_cast<DetRod const*>(rod));
    PhiBorderFinder const bf(detRods);
    params_.btlRodsOverlap = bf.isPhiOverlapping() ? 1 : 0;
    params_.btlRodsPeriodic = bf.isPhiPeriodic() ? 1 : 0;
    for (int32_t r = 0; r < nRods; ++r)
      rodView[r].border() = bf.phiBorders()[r];
  }

  void MtdTrackExtenderInputPacker::fillTracks(::reco::TrackCollection const& tracks,
                                               MagneticField const& field,
                                               MtdTrackInSoA::View tv) const {
    int32_t const nTracks = tracks.size();
    for (int32_t i = 0; i < nTracks; ++i) {
      auto const& trk = tracks[i];
      auto row = tv[i];
      row.valid() = trk.extra().isAvailable() ? 1 : 0;
      row.charge() = trk.charge();
      row.x0() = trk.vx();
      row.y0() = trk.vy();
      row.z0() = trk.vz();
      row.ptPca() = trk.pt();
      row.pPca() = trk.p();
      row.cosThetaPca() = trk.pz() / trk.p();
      row.sigmaPPca() =
          std::sqrt(trk.covariance(::reco::TrackBase::i_qoverp, ::reco::TrackBase::i_qoverp)) * trk.p() * trk.p();
      if (!row.valid()) {
        row.bz() = 0.f;
        row.outX() = row.outY() = row.outZ() = 0.f;
        row.outPx() = row.outPy() = row.outPz() = 0.f;
        row.outCov() = Vector15f::Zero();
        continue;
      }
      auto const& op = trk.outerPosition();
      auto const& om = trk.outerMomentum();
      row.outX() = op.x();
      row.outY() = op.y();
      row.outZ() = op.z();
      row.outPx() = om.x();
      row.outPy() = om.y();
      row.outPz() = om.z();
      row.bz() = field.inTesla(GlobalPoint(op.x(), op.y(), op.z())).z();
      auto const& c = trk.extra()->outerStateCovariance();
      Vector15f cv;
      int k = 0;
      for (int a = 0; a < 5; ++a)
        for (int b = 0; b <= a; ++b)
          cv(k++) = c(a, b);
      row.outCov() = cv;
    }
  }

  int32_t MtdTrackExtenderInputPacker::prepareHits(MTDTrackingDetSetVector const& hits,
                                                   GlobalTrackingGeometry const& geometry) {
    refs_.clear();
    refs_.reserve(hits.dataSize());
    double sumRef[kNLayers] = {0, 0, 0, 0, 0};
    int nRef[kNLayers] = {0, 0, 0, 0, 0};
    for (int l = 0; l < kNLayers; ++l) {
      params_.layerSpread[l] = 0.f;
      params_.maxHitErr[l] = 0.f;
    }
    for (auto const& detSet : hits) {
      DetId const id(detSet.detId());
      GeomDet const* det = geometry.idToDet(id);
      if (det == nullptr)
        continue;
      MTDDetId const mid(id);
      int layer = 0;
      if (mid.mtdSubDetector() == MTDDetId::ETL) {
        ETLDetId const eid(id);
        layer = (eid.zside() > 0 ? 3 : 1) + (eid.nDisc() - 1);
      }
      auto const& sp = det->surface().position();
      sumRef[layer] += layer == 0 ? std::hypot(sp.x(), sp.y()) : sp.z();
      nRef[layer] += 1;
      int btlCell = -1;
      if (layer == 0) {
        auto const it = btlModuleIndex_.find(id.rawId());
        if (it == btlModuleIndex_.end())
          continue;  // not part of the legacy navigation: the legacy can never find these hits
        btlCell = it->second;
      }
      for (auto const& hit : detSet) {
        auto const g = det->surface().toGlobal(hit.localPosition());
        refs_.push_back({layer == 0 ? btlCell : CellGrid::cellOf(layer, g.x(), g.y(), g.z()), layer, det, &hit});
        auto const e = hit.localPositionError();
        params_.maxHitErr[layer] = std::max(params_.maxHitErr[layer], std::sqrt(std::max(e.xx(), e.yy())));
      }
    }
    for (int l = 1; l < kNLayers; ++l)
      params_.layerRef[l] = nRef[l] > 0 ? sumRef[l] / nRef[l] : (l < 3 ? -300.f : 300.f);
    for (auto const& r : refs_) {
      auto const& sp = r.det->surface().position();
      float const d =
          r.layer == 0 ? std::hypot(sp.x(), sp.y()) - params_.layerRef[0] : sp.z() - params_.layerRef[r.layer];
      params_.layerSpread[r.layer] = std::max(params_.layerSpread[r.layer], std::abs(d));
    }
    // stable sort by cell keeps the input order inside a cell: deterministic
    std::stable_sort(refs_.begin(), refs_.end(), [](HitRef const& a, HitRef const& b) { return a.cell < b.cell; });
    return refs_.size();
  }

  void MtdTrackExtenderInputPacker::fillHits(MTDTrackingDetSetVector const& hits,
                                             MtdHitInSoA::View hv,
                                             MtdCellSoA::View cv) const {
    for (int32_t c = 0; c <= CellGrid::kNCells; ++c)
      cv[c].start() = 0;
    int32_t const nHits = refs_.size();
    for (int32_t h = 0; h < nHits; ++h) {
      auto const& r = refs_[h];
      auto const& surf = r.det->surface();
      auto const& rot = surf.rotation();
      auto const& sp = surf.position();
      auto const& hit = *r.hit;
      auto const lp = hit.localPosition();
      auto const le = hit.localPositionError();
      auto const g = surf.toGlobal(lp);
      auto row = hv[h];
      row.layer() = r.layer;
      row.detId() = hit.geographicalId().rawId();
      row.orig() = int32_t(r.hit - hits.data().data());
      row.planeX() = sp.x();
      row.planeY() = sp.y();
      row.planeZ() = sp.z();
      row.axX() = rot.xx();
      row.axY() = rot.xy();
      row.axZ() = rot.xz();
      row.ayX() = rot.yx();
      row.ayY() = rot.yy();
      row.ayZ() = rot.yz();
      row.nX() = rot.zx();
      row.nY() = rot.zy();
      row.nZ() = rot.zz();
      row.halfX() = 0.5f * surf.bounds().width();
      row.halfY() = 0.5f * surf.bounds().length();
      row.lx() = lp.x();
      row.ly() = lp.y();
      row.exx() = le.xx();
      row.exy() = le.xy();
      row.eyy() = le.yy();
      row.time() = hit.time();
      row.timeError() = hit.timeError();
      row.gx() = g.x();
      row.gy() = g.y();
      row.gz() = g.z();
      cv[r.cell + 1].start() += 1;
    }
    for (int32_t c = 0; c < CellGrid::kNCells; ++c)
      cv[c + 1].start() += cv[c].start();
  }

}  // namespace ALPAKA_ACCELERATOR_NAMESPACE::mtdtrackextender
