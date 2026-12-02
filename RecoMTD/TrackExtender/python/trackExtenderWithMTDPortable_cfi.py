import FWCore.ParameterSet.Config as cms
from RecoMTD.TrackExtender.trackExtenderWithMTD_cfi import trackExtenderWithMTD as _trackExtenderWithMTD

# MTD track extension with Alpaka (see Configuration.ProcessModifiers.trackExtenderWithMTDPortable_cff):
#   generalTracks, mtdTrackingRecHits -> trackExtenderWithMTDSoA (device, one row per track, transient)
#                                     -> trackExtenderWithMTDFromSoA (the products of TrackExtenderWithMTD)
# Same inputs and MTDHitMatcher cuts as the legacy module; there is no track refit and no vertex constraint.

trackExtenderWithMTDSoA = cms.EDProducer('TrackExtenderWithMTDPortable@alpaka',
    tracksSrc = _trackExtenderWithMTD.tracksSrc,
    hitsSrc = _trackExtenderWithMTD.hitsSrc,
    MTDHitMatcher = cms.PSet(
        estimatorMaxChi2 = _trackExtenderWithMTD.MTDHitMatcher.estimatorMaxChi2,
        estimatorMaxNSigma = _trackExtenderWithMTD.MTDHitMatcher.estimatorMaxNSigma,
        btlChi2Cut = _trackExtenderWithMTD.MTDHitMatcher.btlChi2Cut,
        btlTimeChi2Cut = _trackExtenderWithMTD.MTDHitMatcher.btlTimeChi2Cut,
        etlChi2Cut = _trackExtenderWithMTD.MTDHitMatcher.etlChi2Cut,
        etlTimeChi2Cut = _trackExtenderWithMTD.MTDHitMatcher.etlTimeChi2Cut,
        bsTimeSpread = _trackExtenderWithMTD.MTDHitMatcher.bsTimeSpread
    )
)

# with the legacy label trackExtenderWithMTD (replaced by the modifier), the downstream modules read it unchanged
trackExtenderWithMTDFromSoA = cms.EDProducer('TrackExtenderWithMTDFromSoAProducer',
    tracksSrc = _trackExtenderWithMTD.tracksSrc,
    soaSrc = cms.InputTag('trackExtenderWithMTDSoA'),
    trackClones = cms.bool(True),
    hitsSrc = _trackExtenderWithMTD.hitsSrc
)
