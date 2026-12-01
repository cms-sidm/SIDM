# pylint: disable=import-error  # CMSSW_10_6_29 (FWLite, cmsRun) modules
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
opts = VarParsing('analysis')
opts.register('mode', 'aod', VarParsing.multiplicity.singleton, VarParsing.varType.string, 'aod or csv')
opts.register('inCsv', '', VarParsing.multiplicity.singleton, VarParsing.varType.string, 'pair file for csv mode')
opts.register('fits', 'full:full:10:0.01:0', VarParsing.multiplicity.singleton, VarParsing.varType.string, 'name:cov:iters:dist:shift3D,...')
opts.register('outPrefix', 'out', VarParsing.multiplicity.singleton, VarParsing.varType.string, 'output prefix')
opts.parseArguments()
from Configuration.Eras.Era_Run2_2018_cff import Run2_2018
process = cms.Process('DSAVTX', Run2_2018)
process.load('Configuration.StandardSequences.Services_cff')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.MessageLogger.cerr.FwkReport.reportEvery = 500
process.load('Configuration.StandardSequences.GeometryRecoDB_cff')
process.load('Configuration.StandardSequences.MagneticField_cff')
process.load('Configuration.StandardSequences.FrontierConditions_GlobalTag_cff')
from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, '106X_upgrade2018_realistic_v16_L1v1', '')
process.load('TrackingTools.TransientTrack.TransientTrackBuilder_cfi')
if opts.mode == 'aod':
    process.source = cms.Source('PoolSource', fileNames=cms.untracked.vstring(opts.inputFiles))
    process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(opts.maxEvents))
else:
    process.source = cms.Source('EmptySource', firstRun=cms.untracked.uint32(1))
    process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(1))
process.dbg = cms.EDAnalyzer('DsaVtxDebug',
    mode=cms.string(opts.mode), inCsv=cms.string(opts.inCsv),
    dsaMuons=cms.InputTag('displacedStandAloneMuons'), beamspot=cms.InputTag('offlineBeamSpot'),
    outPairs=cms.string(opts.outPrefix + '_pairs.tsv'), outTracks=cms.string(opts.outPrefix + '_tracks.tsv'),
    fits=cms.VPSet())
def fv(name, cov='full', it=10, dist=0.01, s3=0):
    return cms.PSet(name=cms.string(name), cov=cms.string(cov), maxNbrOfIterations=cms.int32(it),
                    maxDistance=cms.double(dist), shift3D=cms.int32(s3))
for f in opts.fits.split(','):
    name, cov, it, dist, s3 = f.split(':')
    process.dbg.fits.append(fv(name, cov, int(it), float(dist), int(s3)))
process.p = cms.Path(process.dbg)
