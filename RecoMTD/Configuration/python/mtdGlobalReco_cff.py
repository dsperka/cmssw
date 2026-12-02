import FWCore.ParameterSet.Config as cms

from RecoMTD.TrackExtender.trackExtenderWithMTD_cfi import *
from RecoMTD.TimingIDTools.mtdTrackQualityMVA_cfi import *

fastTimingGlobalRecoTask = cms.Task(trackExtenderWithMTD,mtdTrackQualityMVA)
fastTimingGlobalReco = cms.Sequence(fastTimingGlobalRecoTask)

# MTD track extension with Alpaka (no track refit): the SoA producer runs on the device, and the converter keeps
# the label and the products of trackExtenderWithMTD
from Configuration.ProcessModifiers.trackExtenderWithMTDPortable_cff import trackExtenderWithMTDPortable
from RecoMTD.TrackExtender.trackExtenderWithMTDPortable_cfi import trackExtenderWithMTDSoA, trackExtenderWithMTDFromSoA
trackExtenderWithMTDPortable.toReplaceWith(trackExtenderWithMTD, trackExtenderWithMTDFromSoA.clone())
trackExtenderWithMTDPortable.toReplaceWith(fastTimingGlobalRecoTask,
                                           cms.Task(fastTimingGlobalRecoTask.copy(), trackExtenderWithMTDSoA))
