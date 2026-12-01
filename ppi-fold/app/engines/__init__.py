from .boltz import BoltzEngine
from .chai import ChaiEngine
from .colabfold import ColabFoldEngine
from .imported import ImportEngine, load_pae

ENGINES = {e.key: e for e in (BoltzEngine(), ChaiEngine(), ColabFoldEngine())}
IMPORT = ImportEngine()

__all__ = ["ENGINES", "IMPORT", "load_pae"]
