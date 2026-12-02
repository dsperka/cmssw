import FWCore.ParameterSet.Config as cms


def customizeTrackExtenderWithMTDPortable(process, trackClones=True):
    """Replace the legacy TrackExtenderWithMTD by its Alpaka version (MTD track extension without the track refit).

    trackExtenderWithMTDSoA (TrackExtenderWithMTDPortable@alpaka) runs on the device and produces one row per
    input track (transient); trackExtenderWithMTD (TrackExtenderWithMTDFromSoAProducer) converts it to the products
    of the legacy module with the same label and instance names, so every downstream module (mtdTrackQualityMVA,
    tofPID, the 4D vertices, TICL, the MTD validation) reads them unchanged. Both use the input tracks and hits and
    the MTDHitMatcher cuts of the module they replace. trackClones=False drops the track collection, TrackExtras
    and hits of the legacy module and keeps only the ValueMaps on the input tracks.
    """
    legacy = process.trackExtenderWithMTD
    if legacy.useVertex.value():
        raise ValueError('customizeTrackExtenderWithMTDPortable: useVertex = True is not supported by the Alpaka version')
    matcher = legacy.MTDHitMatcher
    process.trackExtenderWithMTDSoA = cms.EDProducer('TrackExtenderWithMTDPortable@alpaka',
        tracksSrc=legacy.tracksSrc,
        hitsSrc=legacy.hitsSrc,
        MTDHitMatcher=cms.PSet(**{name: getattr(matcher, name) for name in (
            'estimatorMaxChi2', 'estimatorMaxNSigma', 'btlChi2Cut', 'btlTimeChi2Cut',
            'etlChi2Cut', 'etlTimeChi2Cut', 'bsTimeSpread')}))
    process.globalReplace('trackExtenderWithMTD', cms.EDProducer('TrackExtenderWithMTDFromSoAProducer',
        tracksSrc=legacy.tracksSrc,
        soaSrc=cms.InputTag('trackExtenderWithMTDSoA'),
        trackClones=cms.bool(trackClones),
        hitsSrc=legacy.hitsSrc))
    # the device module runs when its product is consumed (unscheduled), like the rest of the reconstruction
    process.trackExtenderWithMTDSoATask = cms.Task(process.trackExtenderWithMTDSoA)
    if process.schedule is not None:
        process.schedule.associate(process.trackExtenderWithMTDSoATask)
    else:
        for path in process.paths.values():
            path.associate(process.trackExtenderWithMTDSoATask)
    return process
