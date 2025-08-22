from hist import Hist

def initialize_histograms(output: dict, label: str, options, config: dict) -> dict:
    if label in output["labels"]:
        return output
    else:
        output["labels"].append(label)
    regions_list = [""]
    if options.doRegions:
        print("Regions not implemented yet")
        # Add: define the region histograms, then regions_list += REGION_NAME
    if label == "Default":
        init_hists_default(output, label, regions_list)

    if "Inclusive" in label:
        init_hists_inclusive(output, label, regions_list)

    if "Muon" in label:
        init_hists_with_muons(output, label, regions_list)
    if "Electron" in label:
        init_hists_with_electrons(output, label, regions_list)
    if "ResolvedJets" in label:
        init_hists_with_resolved_jets(output, label, regions_list)

    # Add functions for the histograms you want to plot for other methods and selections ...
    return output

def init_hists_default(output: dict, label: str, regions_list: list = [""]) -> None:
    for r in regions_list:
        output.update(
            {
                    f"{r}nJets_good_{label}": Hist.new.Reg(
                    20,
                    0,
                    20,
                    name=f"{r}nJets_good_{label}",
                    label=r"$N^{ak4\ j}$",
                ).Weight(),
                    f"{r}nFatJets_good_{label}": Hist.new.Reg(
                    20,
                    0,
                    20,
                    name=f"{r}nFatJets_good_{label}",
                    label=r"$N^{ak8\ j}$",
                ).Weight(),
                    f"{r}n_loose_electrons_{label}": Hist.new.Reg(
                    20,
                    0,
                    20,
                    name=f"{r}n_loose_electrons_{label}",
                    label=r"$N^{e}_{\mathrm{loose}}$",
                ).Weight(),
                    f"{r}n_loose_muons_{label}": Hist.new.Reg(
                    20,
                    0,
                    20,
                    name=f"{r}n_loose_muons_{label}",
                    label=r"$N^{\mu}_{\mathrm{loose}}$",
                ).Weight(),
                    f"{r}n_tight_electrons_{label}": Hist.new.Reg(
                    20,
                    0,
                    20,
                    name=f"{r}n_tight_electrons_{label}",
                    label=r"$N^{e}_{\mathrm{tight}}$",
                ).Weight(),
                    f"{r}n_tight_muons_{label}": Hist.new.Reg(
                    20,
                    0,
                    20,
                    name=f"{r}n_tight_muons_{label}",
                    label=r"$N^{\mu}_{\mathrm{tight}}$",
                ).Weight(),
                    f"{r}PuppiMET_pt_{label}": Hist.new.Reg(
                    500,
                    0,
                    500,
                    name=f"{r}PuppiMET_pt_{label}",
                    label=r"$\mathrm{puppi}\ p_{\mathrm{T}}^{\mathrm{miss}}$",
                ).Weight(),
                    f"{r}PuppiMET_sumEt_{label}": Hist.new.Reg(
                    500,
                    0,
                    500,
                    name=f"{r}PuppiMET_sumEt_{label}",
                    label=r"$\mathrm{puppi}\ E_{\mathrm{T}}^{\mathrm{miss}}$",
                ).Weight(),

            }
        )
        
        if r == "":
            output.update(
            {
                f"{r}PV_npvsGood_{label}": Hist.new.Reg(
                    100,
                    0,
                    100,
                    name=f"{r}PV_npvsGood_{label}",
                    label=r"$nPV$",
                ).Weight(),
                }
            )



def init_hists_inclusive(output: dict, label: str, regions_list: list = [""]) -> None:
    for r in regions_list:
        output.update(
            {
                f"{r}dijet_mass_{label}": Hist.new.Reg(
                    1000,
                    0,
                    1000,
                    name=f"{r}dijet_mass_{label}",
                    label=r"$m^{\mathrm{jj}}$",
                ).Weight(),
                f"{r}dijet_deltaEta_{label}": Hist.new.Reg(
                    100,
                    0,
                    10,
                    name=f"{r}dijet_deltaEta_{label}",
                    label=r"$\Delta\eta^{\mathrm{jj}}$",
                ).Weight(),
                f"{r}jet_mass_Z_{label}": Hist.new.Reg(
                    500,
                    0,
                    1000,
                    name=f"{r}jet_mass_Z_{label}",
                    label=r"$m^{Z \rightarrow jj}$",
                ).Weight(),
                f"{r}jet_mass_W_{label}": Hist.new.Reg(
                    500,
                    0,
                    1000,
                    name=f"{r}jet_mass_W_{label}",
                    label=r"$m^{W \rightarrow jj}$",
                ).Weight(),
            }
        )

def init_hists_with_muons(output: dict, label: str, regions_list: list = [""]) -> None:
    for r in regions_list:
        output.update(
            {
                f"{r}topMuon_pt_{label}": Hist.new.Reg(
                    200,
                    0,
                    200,
                    name=f"{r}topMuon_pt_{label}",
                    label=r"$p_{\mathrm{T}}^\mu$",
                ).Weight(),
                f"{r}W_MT_from_topMuon_MET_{label}": Hist.new.Reg(
                    500,
                    0,
                    1000,
                    name=f"{r}W_MT_from_topMuon_MET_{label}",
                    label=r"$m_{\mathrm{T}}^{\mu+\mathrm{MET}}$",
                ).Weight(),
                f"{r}W_from_topMuon_cosThetaStar_{label}": Hist.new.Reg(
                    500,
                    -1,
                    1,
                    name=f"{r}W_from_topMuon_cosThetaStar_{label}",
                    label=r"$cos(\theta^*)^{\mu,W}$",
                ).Weight(),
            }
        )

def init_hists_with_electrons(output: dict, label: str, regions_list: list = [""]) -> None:
    for r in regions_list:
        output.update(
            {
                f"{r}topElectron_pt_{label}": Hist.new.Reg(
                    200,
                    0,
                    200,
                    name=f"{r}topElectron_pt_{label}",
                    label=r"$p_{\mathrm{T}}^e$",
                ).Weight(),
                f"{r}W_MT_from_topElectron_MET_{label}": Hist.new.Reg(
                    500,
                    0,
                    1000,
                    name=f"{r}W_MT_from_topElectron_MET_{label}",
                    label=r"$m_{\mathrm{T}}^{e+\mathrm{MET}}$",
                ).Weight(),
                f"{r}W_from_topElectron_cosThetaStar_{label}": Hist.new.Reg(
                    500,
                    -1,
                    1,
                    name=f"{r}W_from_topElectron_cosThetaStar_{label}",
                    label=r"$cos(\theta^*)^{e,W}$",
                ).Weight(),
            }
            )
def init_hists_with_resolved_jets(output: dict, label: str, regions_list: list = [""]) -> None:
    for r in regions_list:
        output.update(
            {
                    f"{r}W_from_resolvedJets_cosThetaStar_{label}": Hist.new.Reg(
                    500,
                    -1,
                    1,
                    name=f"{r}W_from_resolvedJets_cosThetaStar_{label}",
                    label=r"$cos(\theta^*)^{j,W}$",
                ).Weight(),
                }
            )
