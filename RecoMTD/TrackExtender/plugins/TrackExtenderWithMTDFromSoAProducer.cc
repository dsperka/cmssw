// TrackExtenderWithMTDFromSoAProducer: converts the result of TrackExtenderWithMTDPortable (one row per input
// track) to the products of the legacy TrackExtenderWithMTD, with the same instance names and keyed on the input
// tracks, so that every downstream module reads them unchanged. With trackClones = true it also writes the legacy
// default products: one output track per input track (same parameters, there is no refit) carrying t0 and beta,
// with a TrackExtra whose hits are the tracker hits of the track plus the chosen MTD hit(s).

#include <cmath>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "DataFormats/Common/interface/ValueMap.h"
#include "DataFormats/GeometryVector/interface/GlobalPoint.h"
#include "DataFormats/MtdTrackExtenderSoA/interface/MtdTrackExtenderHostCollection.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackExtra.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "DataFormats/TrackerCommon/interface/TrackerTopology.h"
#include "DataFormats/TrackerRecHit2D/interface/MTDTrackingRecHit.h"
#include "DataFormats/TrackingRecHit/interface/TrackingRecHitFwd.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "FWCore/Utilities/interface/InputTag.h"
#include "Geometry/Records/interface/TrackerTopologyRcd.h"

class TrackExtenderWithMTDFromSoAProducer : public edm::global::EDProducer<> {
public:
  explicit TrackExtenderWithMTDFromSoAProducer(edm::ParameterSet const& cfg)
      : tracksToken_{consumes(cfg.getParameter<edm::InputTag>("tracksSrc"))},
        soaToken_{consumes(cfg.getParameter<edm::InputTag>("soaSrc"))},
        clones_{cfg.getParameter<bool>("trackClones")} {
    for (auto const& name : kFloatMaps)
      floatTokens_.push_back(produces<edm::ValueMap<float>>(name));
    npixBarrelToken_ = produces<edm::ValueMap<int>>("npixBarrel");
    npixEndcapToken_ = produces<edm::ValueMap<int>>("npixEndcap");
    assocToken_ = produces<edm::ValueMap<int>>("generalTrackassoc");
    posToken_ = produces<edm::ValueMap<GlobalPoint>>("generalTrackmtdpos");
    if (clones_) {
      clonesToken_ = produces<reco::TrackCollection>();
      extrasToken_ = produces<reco::TrackExtraCollection>();
      hitsOutToken_ = produces<TrackingRecHitCollection>();
      hitsToken_ = consumes(cfg.getParameter<edm::InputTag>("hitsSrc"));
      topoToken_ = esConsumes();
    }
  }

  void produce(edm::StreamID, edm::Event& ev, edm::EventSetup const& es) const override {
    auto const tracksH = ev.getHandle(tracksToken_);
    auto const& tracks = *tracksH;
    auto const v = ev.get(soaToken_).const_view();
    size_t const n = tracks.size();
    if (size_t(v.metadata().size()) != n)
      throw cms::Exception("TrackExtenderWithMTDFromSoAProducer")
          << "the MTD track extension has " << v.metadata().size() << " rows for " << n << " tracks";

    std::vector<std::vector<float>> f(kFloatMaps.size(), std::vector<float>(n));
    std::vector<int> npixB(n), npixE(n), assoc(n);
    std::vector<GlobalPoint> pos(n);
    for (size_t i = 0; i < n; ++i) {
      auto const& trk = tracks[i];
      auto const r = v[i];
      bool const btl = r.btlHit() >= 0, etl = r.etlHit1() >= 0;
      float outermost;
      if (btl || etl)
        outermost = btl ? trk.outerRadius() : trk.outerZ();
      else
        outermost = std::abs(trk.eta()) < 1.5f ? trk.outerRadius() : trk.outerZ();
      float const vals[] = {r.btlChi2(),
                            r.etlChi2(),
                            r.btlTimeChi2(),
                            r.etlTimeChi2(),
                            outermost,
                            float(trk.p()),
                            r.beta(),
                            r.t0(),
                            r.sigmat0(),
                            r.pathLength(),
                            r.tmtd(),
                            r.sigmatmtd(),
                            r.tofPi(),
                            r.tofK(),
                            r.tofP(),
                            r.sigmaTofPi(),
                            r.sigmaTofK(),
                            r.sigmaTofP()};
      for (size_t k = 0; k < kFloatMaps.size(); ++k)
        f[k][i] = vals[k];
      npixB[i] = trk.hitPattern().numberOfValidPixelBarrelHits();
      npixE[i] = trk.hitPattern().numberOfValidPixelEndcapHits();
      assoc[i] = i;
      pos[i] = GlobalPoint(r.mtdPosX(), r.mtdPosY(), r.mtdPosZ());
    }
    for (size_t k = 0; k < kFloatMaps.size(); ++k)
      putValueMap(ev, tracksH, f[k], floatTokens_[k]);
    putValueMap(ev, tracksH, npixB, npixBarrelToken_);
    putValueMap(ev, tracksH, npixE, npixEndcapToken_);
    putValueMap(ev, tracksH, assoc, assocToken_);
    putValueMap(ev, tracksH, pos, posToken_);

    if (clones_)
      putTrackClones(ev, es, tracks, v);
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("tracksSrc", edm::InputTag("generalTracks"));
    desc.add<edm::InputTag>("soaSrc", edm::InputTag("trackExtenderWithMTDSoA"));
    desc.add<bool>("trackClones", true)
        ->setComment(
            "also write the legacy default products: one track per input track with t0 and beta, its TrackExtra "
            "and hits (tracker hits plus the chosen MTD hits)");
    desc.add<edm::InputTag>("hitsSrc", edm::InputTag("mtdTrackingRecHits"))
        ->setComment("the MTD hits read by TrackExtenderWithMTDPortable, for the track clones");
    descriptions.addWithDefaultLabel(desc);
  }

private:
  void putTrackClones(edm::Event& ev,
                      edm::EventSetup const& es,
                      reco::TrackCollection const& tracks,
                      reco::MtdTrackExtenderSoA::ConstView v) const {
    auto const& topo = es.getData(topoToken_);
    auto const& mtdHits = ev.get(hitsToken_).data();
    size_t const n = tracks.size();

    // hits: the tracker hits of each track followed by its chosen MTD hits
    auto outHits = std::make_unique<TrackingRecHitCollection>();
    std::vector<std::pair<size_t, size_t>> hitRange(n, {0, 0});
    for (size_t i = 0; i < n; ++i) {
      auto const& trk = tracks[i];
      if (!trk.extra().isAvailable())
        continue;
      auto const r = v[i];
      size_t const first = outHits->size();
      for (auto const& hit : trk.recHits())
        outHits->push_back(hit->clone());
      for (int32_t idx : {r.btlHit(), r.etlHit1(), r.etlHit2()})
        if (idx >= 0 && size_t(idx) < mtdHits.size())
          outHits->push_back(mtdHits[idx].clone());
      hitRange[i] = {first, outHits->size() - first};
    }
    auto const hitsH = ev.put(hitsOutToken_, std::move(outHits));
    TrackingRecHitRefProd const hitsRefProd(hitsH);

    auto out = std::make_unique<reco::TrackCollection>();
    auto extras = std::make_unique<reco::TrackExtraCollection>();
    std::vector<int32_t> extraIndex(n, -1);
    out->reserve(n);
    for (size_t i = 0; i < n; ++i) {
      auto const& trk = tracks[i];
      auto const r = v[i];
      float const sigmat0 = r.sigmat0();
      out->emplace_back(trk.chi2(),
                        trk.ndof(),
                        trk.referencePoint(),
                        trk.momentum(),
                        trk.charge(),
                        trk.covariance(),
                        trk.algo(),
                        reco::TrackBase::undefQuality,
                        r.t0(),
                        r.beta(),
                        sigmat0 > 0.f ? sigmat0 * sigmat0 : -1.f,
                        r.timed() ? r.sigmaBeta() * r.sigmaBeta() : -1.f);
      auto& c = out->back();
      c.setQualityMask(trk.qualityMask());
      if (!trk.extra().isAvailable())
        continue;
      auto const& ox = *trk.extra();
      extras->emplace_back(ox.outerPosition(),
                           ox.outerMomentum(),
                           ox.outerOk(),
                           ox.innerPosition(),
                           ox.innerMomentum(),
                           ox.innerOk(),
                           ox.outerStateCovariance(),
                           ox.outerDetId(),
                           ox.innerStateCovariance(),
                           ox.innerDetId(),
                           ox.seedDirection(),
                           ox.seedRef());
      auto const [first, count] = hitRange[i];
      extras->back().setHits(hitsRefProd, first, count);
      extraIndex[i] = extras->size() - 1;
      for (size_t h = first; h < first + count; ++h)
        c.appendHitPattern((*hitsH)[h], topo);
    }
    auto const extrasH = ev.put(extrasToken_, std::move(extras));
    for (size_t i = 0; i < n; ++i)
      if (extraIndex[i] >= 0)
        (*out)[i].setExtra(reco::TrackExtraRef(extrasH, extraIndex[i]));
    ev.put(clonesToken_, std::move(out));
  }

  template <class T>
  static void putValueMap(edm::Event& ev,
                          edm::Handle<reco::TrackCollection> const& h,
                          std::vector<T> const& vec,
                          edm::EDPutTokenT<edm::ValueMap<T>> const& token) {
    auto out = std::make_unique<edm::ValueMap<T>>();
    typename edm::ValueMap<T>::Filler filler(*out);
    filler.insert(h, vec.begin(), vec.end());
    filler.fill();
    ev.put(token, std::move(out));
  }

  // the float ValueMaps of TrackExtenderWithMTD, in the order of the values filled in produce()
  inline static const std::vector<std::string> kFloatMaps = {"btlMatchChi2",
                                                             "etlMatchChi2",
                                                             "btlMatchTimeChi2",
                                                             "etlMatchTimeChi2",
                                                             "generalTrackOutermostHitPosition",
                                                             "generalTrackp",
                                                             "generalTrackBeta",
                                                             "generalTrackt0",
                                                             "generalTracksigmat0",
                                                             "generalTrackPathLength",
                                                             "generalTracktmtd",
                                                             "generalTracksigmatmtd",
                                                             "generalTrackTofPi",
                                                             "generalTrackTofK",
                                                             "generalTrackTofP",
                                                             "generalTrackSigmaTofPi",
                                                             "generalTrackSigmaTofK",
                                                             "generalTrackSigmaTofP"};

  edm::EDGetTokenT<reco::TrackCollection> const tracksToken_;
  edm::EDGetTokenT<reco::MtdTrackExtenderHostCollection> const soaToken_;
  bool const clones_;
  std::vector<edm::EDPutTokenT<edm::ValueMap<float>>> floatTokens_;
  edm::EDPutTokenT<edm::ValueMap<int>> npixBarrelToken_, npixEndcapToken_, assocToken_;
  edm::EDPutTokenT<edm::ValueMap<GlobalPoint>> posToken_;
  edm::EDPutTokenT<reco::TrackCollection> clonesToken_;
  edm::EDPutTokenT<reco::TrackExtraCollection> extrasToken_;
  edm::EDPutTokenT<TrackingRecHitCollection> hitsOutToken_;
  edm::EDGetTokenT<MTDTrackingDetSetVector> hitsToken_;
  edm::ESGetToken<TrackerTopology, TrackerTopologyRcd> topoToken_;
};

DEFINE_FWK_MODULE(TrackExtenderWithMTDFromSoAProducer);
