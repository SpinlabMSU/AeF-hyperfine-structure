#!/usr/bin/env python3
## unit_scaler -- performs unit conversions.
# This file is part of the AeF-hyperfine-structure program. 
    
# AeF-hyperfine-structure is free software: you can redistribute it and/or
# modify it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License, or 
# (at your option) any later version.

# AeF-hyperfine-structure is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
# or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for
# more details.

# You should have received a copy of the GNU General Public License along with
# AeF-hyperfine-structure. If not, see <https://www.gnu.org/licenses/>.
### Triangular_state_plotter
# system imports
from dataclasses import dataclass

@dataclass
class UnitInfo:
    letter:str
    scale:float



scale_map = {
    'y' : 1E-24,
    'z' : 1E-21,
    'a' : 1E-18,
    'f' : 1E-15,
    'p' : 1E-12,
    'n' : 1E-09,
    'u' : 1E-06,
    'm' : 1E-03,
    ' ' : 1E+00,
    'k' : 1E+03,
    'M' : 1E+06,
    'G' : 1E+09,
    'T' : 1E+12,
    'P' : 1E+15,
    'E' : 1E+18,
    'Z' : 1E+21,
    'Y' : 1E+24
}

def scale_to_iso(val, unit):
    assert unit in scale_map, "Unit must be in scale map"
    return val * scale_map[unit]
        

def convert_to_scale(val, from_scale, to_scale):
    assert from_scale in scale_map, "Unit to convert from must be in scale map"
    assert to_scale in scale_map, "Unit to convert to must be in scale map"
    scale = scale_map[from_scale] / scale_map[to_scale]
    return val * scale

