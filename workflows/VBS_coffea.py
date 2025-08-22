from typing import Optional

import awkward as ak
import numpy as np
import pandas as pd
import vector
from coffea import processor
from workflows.utils import pandas_utils
from workflows import VBS_utils
import json

class VBS_ana(processor.ProcessorABC):
    def __init__(
        self,
        isMC: int,
        era: str,
        sample: str,
        physics_process: str,
        output_location: Optional[str],
        accum: Optional[bool] = None,
        ) -> None:
        self.output_location = output_location
        self.era = era.lower()
        self.isMC = isMC
        self.sample = sample
        self.physics_process = physics_process
        self.accum = accum
        self.out_vars = pd.DataFrame()
        self._accumulator = processor.dict_accumulator({})
        with open("data/xsections.json","r") as fxsection:
            dict_xsection = json.load(fxsection)
        if self.isMC:
            try:
                self.xsection = dict_xsection[self.sample]
            except NameError:
                print("sample "+self.sample+" xsection not found in data/xsections.json")
        else:
            self.xsection = 1.0

    @property
    def accumulator(self):
        return self._accumulator

    def eventSelection(self, events):
        return events

    def jet_ak4(self, Jets):
        Jets_awk = ak.zip(
            {
                "pt": Jets.pt,
                "eta": Jets.eta,
                "phi": Jets.phi,
                "mass": Jets.mass,
                "jetId": Jets.jetId
            },
            with_name="Momentum4D",
        )
        #more filter ...
        jet_Cut = (Jets_awk.pt > 30) & (abs(Jets_awk.eta) < 4.7) & (Jets_awk.jetId == 6)
        return Jets_awk[jet_Cut]

    def jet_ak8(self, FatJets):
        FatJets_awk = ak.zip(
            {
                "pt": FatJets.pt,
                "eta": FatJets.eta,
                "phi": FatJets.phi,
                "mass": FatJets.mass,
            },
            with_name="Momentum4D",
        )
        #more filter ...
        fatjet_Cut = (FatJets_awk.pt > 200) & (abs(FatJets_awk.eta)<2.4)
        return FatJets_awk[fatjet_Cut]

    def initializeColumns(self,label):
        self.columns = ["dijet_mass",
                "dijet_deltaEta",
                "topMuon_pt",
                "topMuon_phi",
                "topMuon_mt",
                "W_MT_from_topMuon_MET",
                "topElectron_pt",
                "topElectron_phi",
                "topElectron_mt",
                "W_MT_from_topElectron_MET",
                "jet_mass_Z",
                "jet_mass_W"]
        for iCol in range(len(self.columns)):
            self.columns[iCol] = self.columns[iCol] + label


    def storeEventVars(
        self,
        events,
        ak4_jets,
        ak8_jets,
        loose_electrons,
        loose_muons,
        tight_electrons,
        tight_muons,
    ):
        if self.accum:
            if "dask" in self.accum:
                prefix = "dask-worker-space/"
        self.out_vars["event"] = events.event.to_list()
        self.out_vars["run"] = events.run

        self.out_vars["luminosityBlock"] = events.luminosityBlock
        self.out_vars["nJets_good"] = ak.num(ak4_jets).to_list()
        self.out_vars["nFatJets_good"] = ak.num(ak8_jets).to_list()
        self.out_vars["n_loose_electrons"] = ak.to_numpy(ak.num(loose_electrons))
        self.out_vars["n_loose_muons"] = ak.to_numpy(ak.num(loose_muons))
        self.out_vars["n_loose_leps"] = ak.to_numpy(ak.num(loose_electrons)) + ak.to_numpy(ak.num(loose_muons))
        self.out_vars["n_tight_electrons"] = ak.to_numpy(ak.num(tight_electrons))
        self.out_vars["n_tight_muons"] = ak.to_numpy(ak.num(tight_muons))
        self.out_vars["n_tight_leps"] = ak.to_numpy(ak.num(tight_electrons)) + ak.to_numpy(ak.num(tight_muons))
        self.out_vars["PuppiMET_pt"] = ak.to_numpy(events.PuppiMET.pt)
        self.out_vars["PuppiMET_sumEt"] = ak.to_numpy(events.PuppiMET.sumEt)
        self.out_vars["PuppiMET_phi"] = ak.to_numpy(events.PuppiMET.phi)
        if self.isMC:
            self.out_vars["genweight"] = events.genWeight
        else:
            self.out_vars["genweight"] = [
                    1.0 for e in (len(events) * [0])
                ]
        if self.isMC:
            self.out_vars["Pileup_nTrueInt"] = (
                    events.Pileup.nTrueInt
                )
        self.out_vars["PV_npvs"] = events.PV.npvs
        self.out_vars["PV_npvsGood"] = events.PV.npvsGood

    def analysis(self, events, col_label=""):
        # cut on data lumi section, trigger
        events = self.eventSelection(events)

        # put filters
        # ...

        if len(events) == 0:
            print("No events passed trigger. Saving empty outputs.")
            if self.accum == "pandas_merger":
                self.out_vars = pd.DataFrame(["empty"], columns=["empty"])
            elif self.accum:
                self.initializeColumns(col_label)
                for c in self.columns:
                    self.out_vars[c] = np.nan
            return
        looseElectrons, looseMuons, tightElectrons, tightMuons = VBS_utils.getLeptons(events)


        ak4_jets = self.jet_ak4(events.Jet)
        ak8_jets = self.jet_ak8(events.FatJet)

        ak4_jets_deltaR_ak8_jets = VBS_utils.computeIso(ak4_jets,ak8_jets)
        ak4_jets = ak4_jets[ak4_jets_deltaR_ak8_jets > 0.8]
        self.storeEventVars(
            events,
            ak4_jets,
            ak8_jets,
            looseElectrons,
            looseMuons,
            tightElectrons,
            tightMuons
        )
        indices = np.arange(0, len(ak4_jets))
        self.initializeColumns(col_label)

        # preselection
        jetCutResolved = ( (ak.num(ak8_jets, axis=1) == 0) & (ak.num(ak4_jets, axis=1) >= 4) )
        jetCutBoosted = ( (ak.num(ak8_jets, axis=1) == 1) & (ak.num(ak4_jets, axis=1) >= 2) )

        jetCut = ( jetCutResolved | jetCutBoosted )

        # select single lepton from W or a lepton pair from Z
        muonCut = (ak.num(tightMuons,axis = 1) > 0)
        electronCut = (ak.num(tightElectrons,axis = 1) > 0)
        
        leptonCut =  muonCut | electronCut  #TODO: Add cuts on non-prompt background with excess of looser leptons
        
        preselectionCut = (jetCut & leptonCut)

        indices_muon = indices[jetCut & muonCut]
        indices_electron = indices[jetCut & electronCut]
        indices_resolved = indices[jetCutResolved & leptonCut]
        indices_boosted = indices[jetCutBoosted & leptonCut]
        tightMuons = tightMuons[jetCut & muonCut]
        METtoMuons = events.PuppiMET[jetCut & muonCut]
        tightElectrons = tightElectrons[jetCut & electronCut]
        METtoElectrons = events.PuppiMET[jetCut & electronCut]

        ak4_jets = ak4_jets[preselectionCut]
        ak8_jets = ak8_jets[preselectionCut]
        indices = indices[preselectionCut]

        for c in self.columns:
            self.out_vars[c] = np.nan


        if len(ak4_jets) == 0:
            print("No events pass clusterCut.")
            return
        dijet1,dijet2,dijet1_idx,dijet2_idx = VBS_utils.getDijetsHighestMass(ak4_jets)
        self.out_vars.loc[indices, "dijet_mass"+col_label] = (dijet1 + dijet2).mass

        self.out_vars.loc[indices, "dijet_deltaEta"+col_label] = abs((dijet1 - dijet2).eta)


        topMuon = VBS_utils.getTopLepton(tightMuons)
        topElectron = VBS_utils.getTopLepton(tightElectrons)
        self.out_vars.loc[indices_muon, "topMuon_pt"+col_label] = topMuon.pt
        self.out_vars.loc[indices_muon, "topMuon_phi"+col_label] = topMuon.phi
        self.out_vars.loc[indices_muon, "topMuon_mt"+col_label] = VBS_utils.getET(topMuon)
        self.out_vars.loc[indices_muon, "W_MT_from_topMuon_MET"+col_label] = VBS_utils.getWMTFromLepton(topMuon, METtoMuons)
        self.out_vars.loc[indices_muon, "W_from_topMuon_cosThetaStar"+col_label] = VBS_utils.computeCosThetaStar(topMuon,METtoMuons)
        self.out_vars.loc[indices_electron, "topElectron_pt"+col_label] = topElectron.pt
        self.out_vars.loc[indices_electron, "topElectron_mt"+col_label] = VBS_utils.getET(topElectron)
        self.out_vars.loc[indices_electron, "topElectron_phi"+col_label] = topElectron.phi
        self.out_vars.loc[indices_electron, "W_MT_from_topElectron_MET"+col_label] = VBS_utils.getWMTFromLepton(topElectron,METtoElectrons)
        self.out_vars.loc[indices_electron, "W_from_topElectron_cosThetaStar"+col_label] = VBS_utils.computeCosThetaStar(topElectron,METtoElectrons)

        masked_ak4_jets = VBS_utils.removeDijet(ak4_jets,dijet1_idx,dijet2_idx)

        jet_mass_from_Z, jet_mass_from_W = VBS_utils.getJetMassFromV(masked_ak4_jets,ak8_jets)
        self.out_vars.loc[indices, "jet_mass_Z"+col_label] = jet_mass_from_Z
        self.out_vars.loc[indices, "jet_mass_W"+col_label] = jet_mass_from_W
        masked_ak4_jets_resolved = masked_ak4_jets[ (ak.num(masked_ak4_jets,axis=1)>1) & (ak.num(ak8_jets, axis=1) == 0)]
        self.out_vars.loc[indices_resolved, "W_from_resolvedJets_cosThetaStar"+col_label] = VBS_utils.computeCosThetaStarDijet(masked_ak4_jets_resolved[:,0], masked_ak4_jets_resolved[:,1])

    def process(self, events):
        output = self.accumulator.identity()
        dataset = events.metadata["dataset"]

        # gen weights
        if self.isMC:
            self.gensumweight = ak.sum(events.genWeight)
            print("gensumweight ",self.gensumweight)
            print("gensumweight ",self.gensumweight)


        self.analysis(events,"")
        # output result to dask dataframe accumulator
        if self.accum:
            if "dask" in self.accum:
                return self.out_vars

            # output result to iterative/futures accumulator
            if "iterative" in self.accum or "futures" in self.accum:
                # Convert output to the desired format when the accumulator is used
                for c in self.out_vars.columns:
                    output[c] = self.out_vars[c].to_list()
                output = {dataset: self.out_vars}
                return output

            if "pandas_merger" == self.accum:
                # save the out_vars object as a Pandas DataFrame
                pandas_utils.save_dfs(
                    self,
                    [self.out_vars],
                    ["vars"],
                    "ntuple_"
                    + events.behavior["__events_factory__"]._partition_key.replace(
                        "/", "_"
                    )
                    + ".hdf5",
                )
                return output

    def postprocess(self, accumulator):
        return accumulator
