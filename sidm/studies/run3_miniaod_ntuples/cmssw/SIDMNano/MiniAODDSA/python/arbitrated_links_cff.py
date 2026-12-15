import FWCore.ParameterSet.Config as cms

# Arbitrated-identity links of the DSA tracks to prompt PAT muons (plugins/ArbitratedLinkTableProducer.cc), written as
# the tables DSAArb (one row per DSAMuon, same order) and DSAArbPair. Development only: for comparison with the
# cross-cleaning columns of the MiniAOD DSA table, not read by the analysis.

arbitratedLinkTable = cms.EDProducer("ArbitratedLinkTableProducer",
    name = cms.string("DSAArb"),
    dsaMuons = cms.InputTag("displacedStandAloneMuons"),
    muons = cms.InputTag("slimmedMuons"),
    tableMuons = cms.InputTag("linkedObjects", "muons"),
    displacedMuons = cms.InputTag("slimmedDisplacedMuons"),
    displacedMuonTrackExtras = cms.InputTag("slimmedDisplacedMuonTrackExtras"),
    propagator = cms.string("SteppingHelixPropagatorAlong"),
    minPositionDiff = cms.double(1e-6),
)


def add_arbitrated_link_tables(process):
    """Add the two tables to a NANO configuration that already holds the MiniAOD DSA tables (add_miniaod_dsa_tables
    or a function calling it), which load the propagator and the geometry records."""
    process.arbitratedLinkTable = arbitratedLinkTable.clone()
    process.miniAODDSATask.add(process.arbitratedLinkTable)
    return process
