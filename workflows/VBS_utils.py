import awkward as ak
import fastjet
import numpy as np
import pandas as pd
import vector
import numba as nb
from math import cos,sin,cosh,sinh,sqrt
vector.register_awkward()

def getDijetsHighestMass(ak4_jets):
    first_ak4_jet_in_pair, second_ak4_jet_in_pair = ak.unzip(ak.combinations(ak4_jets,2))
    idx = ak.local_index(ak4_jets)
    first_idx_in_pair, second_idx_in_pair = ak.unzip(ak.combinations(idx,2))
    mass_in_pair = (first_ak4_jet_in_pair + second_ak4_jet_in_pair).mass
    argmax_mass_in_pair = ak.argmax(mass_in_pair,axis=-1)
    jet1 = first_ak4_jet_in_pair[ak.local_index(first_ak4_jet_in_pair) == argmax_mass_in_pair][:,0]
    jet2 = second_ak4_jet_in_pair[ak.local_index(second_ak4_jet_in_pair) == argmax_mass_in_pair][:,0]
    idx_jet1 = first_idx_in_pair[ak.local_index(first_idx_in_pair) == argmax_mass_in_pair][:,0]
    idx_jet2 = second_idx_in_pair[ak.local_index(second_idx_in_pair) == argmax_mass_in_pair][:,0]

    return jet1,jet2,idx_jet1,idx_jet2

def getET(particles):
    return np.sqrt(particles.mass**2 + particles.pt**2)

def getWMTFromLepton(lepton,MET):
    return np.sqrt( 2 * lepton.pt * MET.pt * (1 - np.cos(lepton.phi-MET.phi)) )

def removeDijet(ak4_jets,idx_jet1,idx_jet2):
    local_indices = ak.local_index(ak4_jets)
    mask = ~(( local_indices == idx_jet1 ) | ( local_indices == idx_jet2))
    masked_ak4_jets = ak4_jets[~ak.is_none(ak.mask(ak4_jets, mask),axis=-1)]

    return masked_ak4_jets
    

def getJetMassFromV(ak4_jets,ak8_jets):
    first_ak4_jet_in_pair, second_ak4_jet_in_pair = ak.unzip(ak.combinations(ak4_jets,2))
    mass_in_pair = (first_ak4_jet_in_pair + second_ak4_jet_in_pair).mass
    arg_closest_to_Z = ak.argmin(abs(mass_in_pair-91.2),axis=-1)
    arg_closest_to_W = ak.argmin(abs(mass_in_pair-80.4),axis=-1)
    ak4_mass_closest_to_Z = mass_in_pair[ak.local_index(mass_in_pair) == arg_closest_to_Z]
    ak4_mass_closest_to_W = mass_in_pair[ak.local_index(mass_in_pair) == arg_closest_to_W]
    ak8_mass = ak8_jets[ak.local_index(ak8_jets) == 0].mass
    mass_from_Z = ak.where(
            ak.num(ak8_jets, axis=1 ) > 0,
            ak8_mass,
            ak4_mass_closest_to_Z
            )
    mass_from_W = ak.where(
            ak.num(ak8_jets, axis=1 ) > 0,
            ak8_mass,
            ak4_mass_closest_to_W
            )
    return mass_from_Z, mass_from_W

def computeCosThetaStar(lep, met, mW=80.379):
    px_nu = met.pt * np.cos(met.phi)
    py_nu = met.pt * np.sin(met.phi)
    pt_nu2 = px_nu**2 + py_nu**2

    mu = (mW**2) / 2 + lep.px * px_nu + lep.py * py_nu
    a = lep.energy**2 - lep.pz**2
    b = -2 * mu * lep.pz
    c = lep.energy**2 * pt_nu2 - mu**2

    discriminant = b**2 - 4 * a * c
    sqrt_disc = ak.where(discriminant >= 0, np.sqrt(discriminant), 0.0)

    pz_nu_1 = (-b + sqrt_disc) / (2 * a)
    pz_nu_2 = (-b - sqrt_disc) / (2 * a)
    pz_nu = ak.where(abs(pz_nu_1) < abs(pz_nu_2), pz_nu_1, pz_nu_2)

    E_nu = np.sqrt(pt_nu2 + pz_nu**2)

    nu = ak.zip({"px": px_nu, "py": py_nu, "pz": pz_nu, "energy": E_nu},with_name="Momentum4D",)
    dot = lep.energy * nu.energy - (lep.px * nu.px + lep.py * nu.py + lep.pz * nu.pz)

    return (2 * dot / mW**2) - 1


def computeCosThetaStarDijet(jet1, jet2):
    """
    Compute cos(theta*) for a dijet system using reconstructed m_jj.

    Parameters
    ----------
    jet1 : vector array
        4-vector of first jet (e.g., leading pT jet)
    jet2 : vector array
        4-vector of second jet

    Returns
    -------
    cos_theta_star : awkward.Array
        Cosine of angle of jet1 in dijet rest frame
    """
    dijet = jet1 + jet2
    m_jj2 = dijet.mass**2

    # Compute Lorentz scalar product: p1 ⋅ p_jj
    dot = jet1.energy * dijet.energy - (jet1.px * dijet.px + jet1.py * dijet.py + jet1.pz * dijet.pz)

    cos_theta_star = (2 * dot / m_jj2) - 1
    return cos_theta_star



def getLeptons(events):
    # A place holder for lepton selections. Selections needs to be checked with Run3 MUO and EGamma POG recommendations and optimized for this analysis
    Muons = ak.zip(
            {
                "pt": events.Muon.pt,
                "eta": events.Muon.eta,
                "phi": events.Muon.phi,
                "mass": events.Muon.mass,
                "charge": events.Muon.pdgId / (-13),
            },
             with_name="Momentum4D",
    )

    Electrons = ak.zip(
            {
                "pt": events.Electron.pt,
                "eta": events.Electron.eta,
                "phi": events.Electron.phi,
                "mass": events.Electron.mass,
                "charge": events.Electron.pdgId / (-11),
            },
            with_name="Momentum4D",
    )
    cutLooseMuons = (
            (events.Muon.looseId)
            & (events.Muon.pt >= 10)
            & (abs(events.Muon.eta) < 2.4)
            & (events.Muon.pfIsoId >= 2)
    )
    cutLooseElectrons = (
            (events.Electron.cutBased >= 2)
            & (events.Electron.pt >= 10)
            & (
                (abs(events.Electron.eta) < 1.444)
                | (abs(events.Electron.eta) > 1.566)
            )
            & (abs(events.Electron.eta) < 2.5)
    )
    looseMuons = Muons[cutLooseMuons]
    looseElectrons = Electrons[cutLooseElectrons]
    cutTightMuons = (
            (events.Muon.tightId)
            & (events.Muon.pt >= 25)
            & (abs(events.Muon.dxy) <= 0.2)
            & (abs(events.Muon.dz) <= 0.5)
            & (abs(events.Muon.eta) < 2.4)
            & (events.Muon.pfRelIso04_all < 0.15) # TODO: optimization on isolation
            #& (events.Muon.mvaTTH > 0.8) # TODO: optimization on how to reject non-prompt leptons
    )
    cutTightElectrons = (
            (events.Electron.mvaIso >= 0.8)
            #(events.Electron.cutBased_Fall17_V1 >= 3) #2018
            #&(events.Electron.mvaFall17V1Iso_WP90) # 2018
            #& (events.Electron.pfRelIso03_all < 0.06) # 2018
            & (events.Electron.pt >= 28)

            & (
                abs(events.Electron.dxy)
                < 0.05 + 0.05 * (abs(events.Electron.eta) > 1.479)
            )
            & (
                abs(events.Electron.dz)
                < 0.10 + 0.10 * (abs(events.Electron.eta) > 1.479)
            )
            & (
                (abs(events.Electron.eta) < 1.444)
                | (abs(events.Electron.eta) > 1.566)
            )
            & (abs(events.Electron.eta) < 2.5)
            #& (events.Electron.mvaTTH > 0.8) # TODO: optimization on isolation and rejecton of non-prompt background
    )
    tightMuons = Muons[cutTightMuons]
    tightElectrons = Electrons[cutTightElectrons]
    return looseElectrons, looseMuons, tightMuons, tightElectrons

def getTopLepton(leptons):
    argmax_pt = ak.argmax(leptons.pt,axis=-1)
    return leptons[ak.local_index(leptons) == argmax_pt]


def computeIso(arr1_awk, arr2_awk):
    pairs = ak.cartesian({"arr1": arr1_awk, "arr2": arr2_awk}, axis=1, nested=True)
    arr1_grid, arr2_grid = pairs["arr1"],pairs["arr2"]
    deltaR_grid = arr1_grid.deltaR(arr2_grid)
    return ak.fill_none(ak.min(deltaR_grid,axis=2),9999.)
