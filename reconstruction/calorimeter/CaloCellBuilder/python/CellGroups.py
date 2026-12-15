"""
Groups of calorimeter cells, from the cell hash.

The readout group follows the ATLAS front-end boards (FEB): up to 128 channels of
one layer, in a phi sector of 2pi/32. In the barrel this gives, for each side and
sector, 1 (PSB) + 8 (EMB1) + 4 (EMB2) + 2 (EMB3) groups, close to the 1 + 7 + 4 + 2
FEBs of ATLAS (one more in EMB1 because the Lorenzetti barrel goes up to |eta|=1.56).
In the other samplings it is an approximation with the same phi sectors.

Group names: <layer><side>_<eta index>_<phi sector>, e.g. EMB2A_1_05. Side A is
eta > 0 and C is eta < 0. The eta index grows with |eta|.

This file depends only on numpy (the geometry is imported only by all_cells), so it
can be copied and used outside the framework.
"""

__all__ = ["cell_groups", "all_cells", "select_cells"]

import numpy as np

# id: (name, [(eta bins, phi bins, eta bins per group) for each segment])
# For the samplings of the center (both sides in the same volume) the eta bins are the total.
SAMPLINGS = {
  0  : ("PSB"     , [(126,  64, 64)]),
  1  : ("PSE"     , [( 12,  64, 64)]),
  2  : ("EMB1"    , [(958,  64, 64)]),
  3  : ("EMB2"    , [(120, 256, 16)]),
  4  : ("EMB3"    , [( 52, 256, 16)]),
  5  : ("TileCal1", [( 20,  64, 64)]),
  6  : ("TileCal2", [( 18,  64, 64)]),
  7  : ("TileCal3", [(  6,  64, 64)]),
  8  : ("TileExt1", [(  6,  64, 64)]),
  9  : ("TileExt2", [(  7,  64, 64)]),
  10 : ("TileExt3", [(  2,  64, 64)]),
  11 : ("EMEC1"   , [(133,  64, 64), (8, 64, 64), (62, 64, 64), (8, 64, 64)]),
  12 : ("EMEC2"   , [( 44, 256, 16), (8, 64, 64)]),
  13 : ("EMEC3"   , [( 20, 256, 16), (8, 64, 64)]),
  14 : ("HEC1"    , [( 10,  64, 64), (3, 32, 64)]),
  15 : ("HEC2"    , [(  9,  64, 64), (2, 32, 64)]),
  16 : ("HEC3"    , [(  8,  64, 64), (3, 32, 64)]),
}
N_SECTORS = 32
CENTER, RIGHT, LEFT = 0, 1, 2


def cell_groups( hashes ):
  """
  Decode the cell hashes.

  Args:
      hashes: array of cell hashes: (sampling + 17*side)*1e7 + segment*1e6 + bin

  Returns:
      dict of arrays (one entry per cell): sampling, side (+1 for A and -1 for C),
      ieta (group index in eta), sector (phi sector) and group (an unique integer).
      Use group_name to get the name from the integer.
  """
  hashes   = np.asarray( hashes, dtype=np.int64 )
  module   = hashes // 10**7
  sampling = module % 17
  region   = module // 17
  segment  = ( hashes // 10**6 ) % 10
  ibin     = hashes % 10**6
  side     = np.zeros( hashes.shape, dtype=np.int64 )
  ieta     = np.full( hashes.shape, -1, dtype=np.int64 )
  sector   = np.zeros( hashes.shape, dtype=np.int64 )

  for samp, (_, segments) in SAMPLINGS.items():
    offset = 0
    for iseg, (neta, nphi, width) in enumerate(segments):
      for reg in (CENTER, RIGHT, LEFT):
        mask = (sampling==samp) & (segment==iseg) & (region==reg)
        if not mask.any(): continue
        eta_bin, phi_bin = np.divmod( ibin[mask], nphi )
        if (eta_bin >= neta).any():
          raise ValueError(f"Cell hash outside of the {SAMPLINGS[samp][0]} geometry.")
        # distance to eta=0, in bins
        if reg == CENTER:
          right = eta_bin >= neta//2
          dist  = np.where( right, eta_bin - neta//2, neta//2 - 1 - eta_bin )
          side[mask] = np.where( right, 1, -1 )
        elif reg == RIGHT:
          dist = eta_bin; side[mask] = 1
        else:
          dist = neta - 1 - eta_bin; side[mask] = -1
        ieta[mask]   = offset + dist//width
        sector[mask] = phi_bin // ( nphi//N_SECTORS )
      offset += ( (neta//2 if samp in (0,2,3,4,5,6,7) else neta) - 1 )//width + 1

  if (ieta < 0).any():
    raise ValueError("There are cell hashes that do not belong to any known sampling.")

  group = ( (sampling*2 + (side<0))*100 + ieta )*100 + sector
  return { "sampling":sampling, "side":side, "ieta":ieta, "sector":sector, "group":group }


def group_name( group ) -> str:
  """Name of the group from its integer id, e.g. EMB2A_1_05"""
  group = int(group)
  samp_side, ieta, sector = group//10000, (group//100)%100, group%100
  return f"{SAMPLINGS[samp_side//2][0]}{'C' if samp_side%2 else 'A'}_{ieta}_{sector:02d}"


def all_cells():
  """
  All cells of the detector, from the geometry (needs the Lorenzetti environment).

  Returns:
      dict of arrays with hash, eta, phi (centers) and all the outputs of cell_groups.
  """
  from geometry.v1.ECAL import getLArBarrelCfg
  from geometry.v1.TILE import getTileBarrelCfg, getTileExtendedCfg
  from geometry.v1.EMEC import getLArEMECCfg
  from geometry.v1.HEC  import getHECCfg

  def flatten(l):
    return [ x for item in l for x in (flatten(item) if isinstance(item, list) else [item]) ]

  samplings = flatten([ getLArBarrelCfg(), getTileBarrelCfg() ] +
                      [ cfg(left_side=left) for left in (False, True) for cfg in (getTileExtendedCfg, getLArEMECCfg, getHECCfg) ])
  hashes, etas, phis = [], [], []
  for samp in samplings:
    sv, pv = samp.sensitive(), samp.volume()
    # same as CaloCellMaker
    region = RIGHT if pv.ZMin > 0 else LEFT if pv.ZMax < 0 else CENTER
    eta_bins, phi_bins = np.array(sv.EtaBins), np.array(sv.PhiBins)
    neta, nphi = len(eta_bins)-1, len(phi_bins)-1
    eta = eta_bins[:-1] + abs( eta_bins[1]-eta_bins[0] )/2
    phi = phi_bins[:-1] + abs( phi_bins[1]-phi_bins[0] )/2
    hashes.append( (int(samp.Sampling) + 17*region)*10**7 + sv.Segment*10**6 + np.arange(neta*nphi) )
    etas.append( np.repeat(eta, nphi) )
    phis.append( np.tile(phi, neta) )
  cells = { "hash":np.concatenate(hashes), "eta":np.concatenate(etas), "phi":np.concatenate(phis) }
  cells.update( cell_groups(cells["hash"]) )
  return cells


_cells = None

def select_cells( Sampling=None, Side=None, Eta=None, Phi=None, Sector=None, Group=None ):
  """
  Hashes of the cells that pass all the given cuts.

  Args:
      Sampling (str or list): e.g. "EMB2" or ["PSB","EMB1","EMB2","EMB3"].
      Side (str): "A" (eta > 0) or "C" (eta < 0).
      Eta (list): [min, max], for the center of the cell.
      Phi (list): [min, max] between -pi and pi, for the center of the cell.
      Sector (int or list): phi sectors (0 to 31).
      Group (str or list): readout group names, e.g. "EMB2A_1_05".

  Returns:
      List[int]: sorted list of cell hashes.
  """
  global _cells
  if _cells is None: _cells = all_cells()
  as_list = lambda x: list(x) if isinstance(x, (list,tuple,set)) else [x]
  mask = np.ones( len(_cells["hash"]), dtype=bool )

  if Sampling is not None:
    ids = { name:samp for samp, (name,_) in SAMPLINGS.items() }
    unknown = set(as_list(Sampling)) - set(ids)
    if unknown: raise ValueError(f"Unknown sampling: {sorted(unknown)}")
    mask &= np.isin( _cells["sampling"], [ids[name] for name in as_list(Sampling)] )
  if Side is not None:
    mask &= _cells["side"] == {"A":1, "C":-1}[Side]
  if Eta is not None:
    mask &= (_cells["eta"] >= Eta[0]) & (_cells["eta"] < Eta[1])
  if Phi is not None:
    mask &= (_cells["phi"] >= Phi[0]) & (_cells["phi"] < Phi[1])
  if Sector is not None:
    mask &= np.isin( _cells["sector"], as_list(Sector) )
  if Group is not None:
    ids = { group_name(g):g for g in np.unique(_cells["group"]) }
    unknown = set(as_list(Group)) - set(ids)
    if unknown: raise ValueError(f"Unknown group: {sorted(unknown)}")
    mask &= np.isin( _cells["group"], [ids[name] for name in as_list(Group)] )

  return sorted( int(h) for h in _cells["hash"][mask] )
