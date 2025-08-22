import plot_utils
import numpy as np
inDir = "../histmaker/test_hists"

hists_WtoLNu2J = plot_utils.loader(inDir,"2023","WtoLNu-2Jets")
hists_DYto2L2J = plot_utils.loader(inDir,"2023","DYto2L-2Jets")
hists_TT = plot_utils.loader(inDir,"2023","TT")
hists_VBS_WV = plot_utils.loader(inDir,"2023","VBS_WV")
hists_VBS_ZV = plot_utils.loader(inDir,"2023","VBS_ZV")
plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"dijet_mass_Inclusive","2023",[True,True,False,False,False],bins=np.arange(0,1000,40),yrange = [1,5000000], log=True)
plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"dijet_deltaEta_Inclusive","2023",[True,True,False,False,False],bins=np.arange(0,8,0.5),yrange = [1,3000000], log=True)

plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"dijet_mass_InclusiveElectron","2023",[True,True,False,False,False],bins=np.arange(0,1000,40),yrange = [1,5000000], log=True)
plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"dijet_deltaEta_InclusiveElectron","2023",[True,True,False,False,False],bins=np.arange(0,8,0.5),yrange = [1,1500000], log=True)
plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"dijet_mass_InclusiveMuon","2023",[True,True,False,False,False],bins=np.arange(0,1000,40),yrange = [1,5000000], log=True)
plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"dijet_deltaEta_InclusiveMuon","2023",[True,True,False,False,False],bins=np.arange(0,8,0.5),yrange = [1,1000000], log=True)
plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"PuppiMET_pt_Default","2023",[True,True,False,False,False],bins=np.arange(0,200,10),yrange = [1,1000000000], log=True)
plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"PuppiMET_sumEt_Default","2023",[True,True,False,False,False],bins=np.arange(0,500,10),yrange = [1,800000000], log=True)

plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"jet_mass_W_InclusiveElectron","2023",[True,True,False,False,False],bins=np.arange(0,500,10),yrange = [1,1000000], log=True)

plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"jet_mass_W_InclusiveMuon","2023",[True,True,False,False,False],bins=np.arange(0,500,10),yrange = [1,1000000], log=True)

plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"W_MT_from_topElectron_MET_InclusiveElectron","2023",[True,True,False,False,False],bins=np.arange(0,1000,40),yrange = [1,10000000], log=True)

plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"W_MT_from_topMuon_MET_InclusiveMuon","2023",[True,True,False,False,False],bins=np.arange(0,1000,40),yrange = [1,10000000], log=True)

plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"topElectron_pt_InclusiveElectron","2023",[True,True,False,False,False],bins=np.arange(0,200,10),yrange = [1,100000000], log=True)

plot_utils.make_figure_1d([hists_VBS_WV,hists_VBS_ZV,hists_DYto2L2J,hists_TT,hists_WtoLNu2J],["VBS_WV","VBS_ZV","DYto2L-2Jets","TT","WtoLNu-2Jets"],"topMuon_pt_InclusiveMuon","2023",[True,True,False,False,False],bins=np.arange(0,200,10),yrange = [1,10000000], log=True)
