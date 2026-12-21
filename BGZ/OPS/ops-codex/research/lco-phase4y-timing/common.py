import sys,os
os.environ['MKL_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
try:import numba
except ImportError:
    base=Path(sys.prefix).parent.parent/'pkgs'
    for pkg in ['numba-0.59.1-py312hc7c4135_0','llvmlite-0.42.0-py312hf2fb9eb_0']:
        sys.path.insert(0,str(base/pkg/'Lib/site-packages'))
    import numba
from numba import njit
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'lco-phase4v-transport'))
from sim import *
