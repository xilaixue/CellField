"""Secondary CellField study registry. Only explicit parameter dictionaries enter these models."""
from .aux_fields import MODELS as FIELD
from .aux_mechanics import MODELS as MECHANICS
from .aux_echem import MODELS as ECHEM

MODELS = {**MECHANICS, **ECHEM, **FIELD}
