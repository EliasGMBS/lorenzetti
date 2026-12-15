

__all__ = ["AnomalyGenerator", "AnomalyType", "read_brl", "get_cells_from_brl"]


import ROOT, json
from typing import List, Dict
from GaugiKernel import Cpp, LoggingLevel, EnumStringification
from GaugiKernel.macros import *


# Keep in sync with AnomalyGenerator.h
class AnomalyType(EnumStringification):
  DeadModule    = 0
  Dead          = 1
  Noise         = 2
  CoherentNoise = 3
  Distortion    = 4
  HVDrop        = 5


# Type in the bad run list file: (type, allowed parameters and the default values)
_types = {
  "dead"           : ( AnomalyType.Dead          , {} ),
  "noise"          : ( AnomalyType.Noise         , {"NoiseStdFactor":None, "Probability":1.} ),
  "coherent_noise" : ( AnomalyType.CoherentNoise , {"NoiseStdFactor":None, "Probability":1., "Correlation":1.} ),
  "distortion"     : ( AnomalyType.Distortion    , {"SampleGain":1., "SampleOffset":0.} ),
  "hv_drop"        : ( AnomalyType.HVDrop        , {"SignalGain":None, "SignalGainEnd":None} ),
}
_max_samples = 7
_common_keys = {"Type", "Name", "StartEventNumber", "EndEventNumber", "Cells", "Region"}

_cache = {}


def read_brl( path : str ) -> List[Dict]:
  """
  Read the bad run list and return a list of blocks, all in the same format.

  Each run of the file needs StartEventNumber and EndEventNumber (both inclusive), and:

  - Type: "dead", "noise", "coherent_noise", "distortion" or "hv_drop", with the
    parameters listed in the AnomalyGenerator class (C++).
  - Cells (list of hashes) or Region (arguments of CellGroups.select_cells, or a
    list of them). Example: "Region": {"Group": "EMB2A_1_05"}

  Without Type, the run is in the old format: DeadModules, NoiseStdFactor and Cells.
  """
  with open(path, 'r') as f:
    text = f.read()
  # it is called once per sampling and the Region takes some time
  if text in _cache: return _cache[text]

  blocks = []
  for idx, run in enumerate( json.loads(text)['runs'] ):

    def fail( msg ):
      raise ValueError(f"{path}, run {idx}: {msg}")

    run = dict(run)
    if "Type" not in run: # old format
      run["Type"] = "noise"
      if run.pop("DeadModules"):
        run["Type"] = "dead"; run["_module"] = True
        run.pop("NoiseStdFactor", None)

    is_module = run.pop("_module", False)
    if run["Type"] not in _types:
      fail(f"Type {run['Type']} is not valid, use one of {list(_types)}.")
    anomaly_type, params = _types[run["Type"]]

    unknown = set(run) - _common_keys - set(params)
    if unknown:
      fail(f"{sorted(unknown)} not allowed for the type {run['Type']}.")
    if ("Cells" in run) == ("Region" in run):
      fail("use Cells or Region (only one of them).")

    if "Region" in run:
      from CaloCellBuilder.CellGroups import select_cells
      regions = run["Region"] if isinstance(run["Region"], list) else [run["Region"]]
      cells = sorted(set( h for region in regions for h in select_cells(**region) ))
    else:
      cells = [int(h) for h in run["Cells"]]
    if not cells:
      fail("there are no cells.")
    if run["StartEventNumber"] > run["EndEventNumber"]:
      fail("StartEventNumber is after EndEventNumber.")

    block = { "Name"        : run.get("Name", f"{idx}_{run['Type']}"),
              "Type"        : AnomalyType.DeadModule if is_module else anomaly_type,
              "Cells"       : cells,
              "EventRange"  : [int(run["StartEventNumber"]), int(run["EndEventNumber"])] }
    for key, default in params.items():
      block[key] = run.get(key, default)
    if block.get("SignalGainEnd", 0) is None:
      block["SignalGainEnd"] = block["SignalGain"]
    for key in params:
      if block[key] is None: fail(f"{key} is missing.")
    for key in ("Probability", "Correlation"):
      if not 0 <= block.get(key, 0) <= 1: fail(f"{key} must be between 0 and 1.")

    for other in blocks:
      if block["EventRange"][0] <= other["EventRange"][1] and other["EventRange"][0] <= block["EventRange"][1]:
        as_hash = AnomalyType.DeadModule not in (block["Type"], other["Type"])
        if not as_hash or set(block["Cells"]) & set(other["Cells"]):
          print(f"WARNING: {path}: runs {other['Name']} and {block['Name']} overlap. "
                 "For the cells in both of them, only the first one will be applied.")
    blocks.append(block)

  _cache[text] = blocks
  return blocks


def get_cells_from_brl( path : str) -> List[int]:
  """Cells that must be kept in the HIT file (property KeepCells of RootStreamHITMaker)."""
  cells = set()
  for block in read_brl(path):
    if block["Type"] != AnomalyType.DeadModule:
      cells.update( block["Cells"] )
  return cells
    


class AnomalyGenerator( Cpp ):


  def __init__( self, name      : str,
                BadRunListFile  : str,
                OutputLevel     : int=LoggingLevel.toC('INFO'), 
                NoiseMean       : float=0,
                NoiseStd        : float=0,
                Seed            : int=0,
                InputEventKey   : str="Events"
              ):
                
    Cpp.__init__(self, ROOT.AnomalyGenerator(name) )
    self.setProperty( "OutputLevel"     , OutputLevel       )
    self.setProperty( "NoiseMean"       , NoiseMean         )
    self.setProperty( "NoiseStd"        , NoiseStd          )
    self.setProperty( "Seed"            , Seed              )
    self.setProperty( "InputEventKey"   , InputEventKey     )

    blocks = read_brl(BadRunListFile)

    def per_block( key, default ):
      return [ float(block.get(key, default)) for block in blocks ]

    # flat list with the same number of values per block
    def per_sample( key, default ):
      values = []
      for block in blocks:
        value = block.get(key, default)
        value = list(value) if isinstance(value, (list,tuple)) else [value]*_max_samples
        values.extend( [float(v) for v in value] + [float(default)]*(_max_samples-len(value)) )
      return values

    def sample_size( block ):
      sizes = { len(block[key]) for key in ("SampleGain","SampleOffset") if isinstance(block.get(key), (list,tuple)) }
      if len(sizes) > 1 or any( s > _max_samples for s in sizes ):
        raise ValueError(f"{block['Name']}: SampleGain and SampleOffset must have the same size (up to {_max_samples}).")
      return sizes.pop() if sizes else 0

    if blocks:
      self.setProperty( "AnomalyType"      , [int(block["Type"]) for block in blocks] )
      self.setProperty( "Cells"            , [block["Cells"] for block in blocks]     )
      self.setProperty( "EventNumberRange" , [block["EventRange"] for block in blocks])
      self.setProperty( "NoiseStdFactor"   , per_block("NoiseStdFactor", 0)           )
      self.setProperty( "Probability"      , per_block("Probability"   , 1)           )
      self.setProperty( "Correlation"      , per_block("Correlation"   , 0)           )
      self.setProperty( "SignalGain"       , per_block("SignalGain"    , 1)           )
      self.setProperty( "SignalGainEnd"    , per_block("SignalGainEnd" , 1)           )
      self.setProperty( "SampleGain"       , per_sample("SampleGain"   , 1)           )
      self.setProperty( "SampleOffset"     , per_sample("SampleOffset" , 0)           )
      self.setProperty( "SampleSize"       , [sample_size(block) for block in blocks] )

 
