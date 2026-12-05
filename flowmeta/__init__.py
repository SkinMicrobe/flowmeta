"""flowmeta package - integrated metagenomic workflow"""

from .flowmeta_base import flowmeta_base, FlowMetaError
from .flowmeta_amplicon import flowmeta_amplicon, FlowMetaAmplicon

__all__ = [
    'flowmeta_base',
    'FlowMetaError',
    'flowmeta_amplicon',
    'FlowMetaAmplicon',
]

__version__ = "0.4.0"
