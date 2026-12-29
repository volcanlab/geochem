"""
geochem/plt/__init__.py

Geochemical diagrams with Matplotlib
"""

from .tas import tas_diagram, TAS
from .trivar import convert_abc_to_xy, triangle, tridata, AFM, triangle_lineplot
from .trivar import triangle_boundary, ternary
from .spider import spider, spider_norm, spiderplot
from .scatter import scatter
from .harker import harker
from .k2o import k2o_diagram, K2O_SiO2
from .miyashiro import miyashiro_diagram, miyashiro
from .jensen import jensen_diagram, jensen
from .shand import shand_diagram, shand
from .delaroche import R1R2_diagram, R1R2
from .pearce_granite import pearce_granite_diagram, pearce_granite
from .winchester_floyd import winchester_floyd_diagram, winchester_floyd
from .pearce_cann import pearce_cann_diagram, pearce_cann
from .wood import wood_diagram, wood
from .meschede import meschede_diagram, meschede
from .shervais import shervais_diagram, shervais
from .cabanis import cabanis_diagram, cabanis
from .mullen import mullen_diagram, mullen
from .cr_y import cr_y_diagram, cr_y
from .harris import harris_diagram, harris
from .tkp import tkp as tkp, tkp_diagram as tkp_diagram
from .taktip import taktip as taktip, taktip_diagram as taktip_diagram
from .adakite import la_yb_diagram, la_yb, sr_y_diagram, sr_y
from .barker import barker_diagram, barker
from .cmas import cmas_diagram, cmas
from .yoder_tilley import yoder_tilley_diagram, yoder_tilley, yoder_tilley_norm
from .qz_ab_or import qz_ab_or_diagram, qz_ab_or
from .qz_ab_or import streckeisen_lemaitre_diagram, streckeisen_lemaitre
from .piper import piper_diagram as piper_diagram, piper as piper
from .stiff import stiff_diagram as stiff_diagram, stiff as stiff
from .stiff import stiff_sample as stiff_sample
from .giggenbach import cl_so4_hco3 as cl_so4_hco3
from .giggenbach import cl_so4_hco3_diagram as cl_so4_hco3_diagram
from .giggenbach import cl_li_b as cl_li_b, cl_li_b_diagram as cl_li_b_diagram
from .giggenbach import na_k_mg as na_k_mg, na_k_mg_diagram as na_k_mg_diagram

#Import common utilities from the main path
from ..utils import closure, calculate_FeOT, molar_proportions, cation_percent
from ..preproc import preproc 
from ..water import water_meq as water_meq, ion_balance as ion_balance
from ..water import piper_coordinates as piper_coordinates
from ..water import piper_facies as piper_facies
from ..water import geothermometers as geothermometers
from ..water import maturity_index as maturity_index
from ..water import na_k_mg_equilibrium as na_k_mg_equilibrium
from ..parameters import getnames_all, getnames_major, getnames_REE, getnames_trace

from .catalog import catalog as catalog
from .._messages import collect_messages as collect_messages

#To restric functions imported with *
#__all__ = []

