#!/usr/bin/env python3
"""
@author: aforte
"""

from .fault_generator import DippingFault
from .fault_generator import VerticalFault
from .eq_generator import TaperedPareto
from .eq_generator import KaganGamma
from .eq_generator import TruncPareto
from .eq_generator import Characteristic
from .eq_generator import EarthquakeSequence
from .coseismic_landslider import CoseismicLandslider

__all__=["DippingFault",
         "VerticalFault",
         "TaperedPareto",
         "KaganGamma",
         "TruncPareto",
         "Characteristic",
         "EarthquakeSequence",
         "CoseismicLandslider"
         ]
__version__="1.0.0"
__author__="Adam M. Forte"