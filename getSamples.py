import json
import os
datasetfiles = {
        "background":"data/datasets/background.json",
        "signal":"data/datasets/signal.json",
        }
for category in datasetfiles.keys():
    with open(datasetfiles[category],"r") as fdataset:
        datasets = json.load(fdataset)
    for year in datasets.keys():
        os.system(f"mkdir -p data/{category}/{year}")
        for process in datasets[year].keys():
            os.system(f"mkdir -p data/{category}/{year}/{process}")
            for sample in datasets[year][process]:
                print(sample)
                shortname = sample.split("/")[1]
                print(shortname)
                filename = f"data/{category}/{year}/{process}/{shortname}.txt"
                print("make file ",filename)
                command = f"/cvmfs/cms.cern.ch/common/dasgoclient -query=\"file dataset={sample}\" >> {filename}"
                print(command)
                os.system(command)


