#!/usr/bin/env python3
import argparse
import sys
import os

from pathlib            import Path
from typing             import List
from expand_folders     import expand_folders
from GaugiKernel        import LoggingLevel, get_argparser_formatter
from GaugiKernel        import ComponentAccumulator
from RootStreamBuilder  import RootStreamHITReader, recordable
from CaloCellBuilder    import PileupMerge
from RootStreamBuilder  import RootStreamHITMaker

from reco.reco_job import merge_args, update_args, create_parallel_job



def parse_args():
    # create the top-level parser
    parser = argparse.ArgumentParser(
        description='',
        formatter_class=get_argparser_formatter(),
        add_help=False)

    parser.add_argument('-l', '--output-level', action='store',
                        dest='output_level', required=False,
                        type=str, default='INFO',
                        help="The output level messenger.")
    parser.add_argument('-c', '--command', action='store',
                        dest='command', required=False, default="''",
                        help="The preexec command")
    parser.add_argument('--low-pileup-files', action='store', 
                        dest='low_pileup_files', required = True,
                        help = "The event HIT file to be merged (pileup).")
    parser.add_argument('--high-pileup-files', action='store', 
                        dest='high_pileup_files', required = True,
                        help = "The event HIT file to be merged (pileup).")
    parser.add_argument('--pileup-avg', action='store',
                        dest='pileup_avg', required=True,
                        type=int,
                        help="The pileup average.")
    parser.add_argument('--pileup-sigma', action='store',
                        dest='pileup_sigma', required=True,
                        type=int,
                        help="The pileup sigma.")
    parser.add_argument('--save-all-hits', action='store_true',
                        dest='save_all_hits', required=False,
                        help="Save all hits, not only the ones around the truth particles (as in simu_trf.py).")
    parser.add_argument('--mix-bunch-crossings', action='store_true',
                        dest='mix_bunch_crossings', required=False,
                        help="Take each pileup interaction from a random bunch crossing of the minimum bias "
                             "events. Use it with small minimum bias samples, to reduce the reuse of the same interaction.")
    parser.add_argument('--cache-pileup', action='store', type=int, default=0,
                        dest='cache_pileup', required=False,
                        help="Number of minimum bias events kept in memory (about 16 MB each with all the hits). "
                             "Makes the merge much faster when the minimum bias sample fits in memory.")

    parser.add_argument('--seed', action='store', type=int, default=0,
                        dest='seed', required=False,
                        help="Seed of the pileup draws. With a value different from 0 the pileup of each "
                             "event depends only on (seed, run number, event number) and on the minimum bias "
                             "files, so any event can be merged again alone with the same result. "
                             "0 (default) keeps the old behaviour, with a random seed.")

    return merge_args(parser)


def main(events: List[int],
         input_file: str | Path,
         output_file: str | Path,
         logging_level: str,
         low_pileup_files: List[str],
         high_pileup_files: List[str],
         pileup_avg : int,
         pileup_sigma : int,
         command: str,
         save_all_hits : bool=False,
         mix_bunch_crossings : bool=False,
         cache_pileup : int=0,
         seed : int=0):

    if isinstance(input_file, Path):
        input_file = str(input_file)
    if isinstance(output_file, Path):
        output_file = str(output_file)

    outputLevel = LoggingLevel.toC(logging_level)

    exec(command)

    acc = ComponentAccumulator("ComponentAccumulator", output_file)

    reader = RootStreamHITReader("HITReader", 
                                  InputFile       = input_file,
                                  OutputHitsKey   = recordable("Hits"),
                                  OutputEventKey  = recordable("Events"),
                                  OutputTruthKey  = recordable("Particles"),
                                  OutputSeedsKey  = recordable("Seeds"),
                                  OutputLevel     = outputLevel,
                                )
    reader.merge(acc)

    pileup = PileupMerge( "PileupMerge", 
                          LowPileupInputFiles = low_pileup_files,
                          HighPileupInputFiles= high_pileup_files,
                          PileupAvg           = pileup_avg,
                          PileupSigma         = pileup_sigma,
                          MixBunchCrossings   = mix_bunch_crossings,
                          CacheSize           = cache_pileup,
                          Seed                = seed,
                          InputHitsKey        = recordable("Hits"),
                          InputEventKey       = recordable("Events"),
                          OutputHitsKey       = "Hits_Merged",
                          OutputEventKey      = "Events_Merged",
                          OutputLevel         = outputLevel
                        )
    acc += pileup

    HIT = RootStreamHITMaker( "RootStreamHITMaker",
                               # input from context
                               InputHitsKey    = "Hits_Merged",
                               InputEventKey   = "Events_Merged",
                               InputTruthKey   = recordable("Particles"),
                               InputSeedsKey   = recordable("Seeds"),
                               # output to file
                               OutputHitsKey   = recordable("Hits"),
                               OutputEventKey  = recordable("Events"),
                               OnlyRoI         = not save_all_hits,
                               OutputLevel     = outputLevel)
    acc += HIT
    acc.run(events)



def run(args):

    args.low_pileup_files  = Path(args.low_pileup_files)
    args.high_pileup_files = Path(args.high_pileup_files)

    if not args.low_pileup_files.exists():
        raise FileNotFoundError(f"Low Pileup input files {args.low_pileup_files} not found.")
    if args.low_pileup_files.is_dir():
        # sorted, so the order of the files (and the drawn events) does not depend on the file system
        args.low_pileup_files = sorted(expand_folders(os.path.abspath(args.low_pileup_files)))
    else:
        args.low_pileup_files = [os.path.abspath(args.low_pileup_files)]
   
    if not args.high_pileup_files.exists():
        raise FileNotFoundError(f"High Pileup input files {args.high_pileup_files} not found.")
    if args.high_pileup_files.is_dir():
        # sorted, so the order of the files (and the drawn events) does not depend on the file system
        args.high_pileup_files = sorted(expand_folders(os.path.abspath(args.high_pileup_files)))
    else:
        args.high_pileup_files = [os.path.abspath(args.high_pileup_files)]

    pool = create_parallel_job(args)
    pool( main, 
         logging_level    = args.output_level,
         low_pileup_files = args.low_pileup_files,
         high_pileup_files= args.high_pileup_files,
         pileup_avg       = args.pileup_avg,
         pileup_sigma     = args.pileup_sigma,
         command          = args.command,
         save_all_hits    = args.save_all_hits,
         mix_bunch_crossings = args.mix_bunch_crossings,
         cache_pileup     = args.cache_pileup,
         seed             = args.seed
         )
    
   



if __name__ == "__main__":
    parser=parse_args()
    if len(sys.argv) == 1:
        parser.print_help()
        sys.exit(1)
    args = parser.parse_args()
    args = update_args(args)
    run(args)
