import argparse
import os

# Import coffea specific features
from coffea import processor
from coffea.processor import Runner, futures_executor, run_uproot_job

from workflows import VBS_coffea

# SUEP Repo Specific
from workflows.utils import merger

# Begin argparse
parser = argparse.ArgumentParser("")
parser.add_argument("--isMC", type=int, default=1, help="")
parser.add_argument("--era", type=str, default="2018", help="")
parser.add_argument("--infile", required=True, type=str, default=None, help="")
parser.add_argument("--dataset", type=str, default="X", help="")
parser.add_argument("--physics-process", type=str, default="X", help="")
parser.add_argument("--outfile", type=str, default="out.hdf5", help="")
options = parser.parse_args()

out_dir = os.getcwd()
modules_era = []

modules_era.append(
    VBS_coffea.VBS_ana(
        isMC=options.isMC,
        era=str(options.era),
        sample=options.dataset,
        physics_process=options.physics_process,
        output_location=out_dir,
        accum="pandas_merger",
    )
)

for instance in modules_era:
    runner = processor.Runner(
        executor=processor.FuturesExecutor(compression=None, workers=1),
        schema=processor.NanoAODSchema,
        xrootdtimeout=60,
        chunksize=1000000,
    )

    runner.automatic_retries(
        retries=3,
        skipbadfiles=False,
        func=runner.run,
        fileset={options.dataset: [options.infile]},
        treename="Events",
        processor_instance=instance,
    )

    merger.merge(options, pattern="ntuple_*.hdf5", outFile=options.outfile)

