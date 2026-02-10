from importlib.metadata import version, PackageNotFoundError

# 1. Expose the Version
try:
    __version__ = version("pathofetch")
except PackageNotFoundError:
    # If the package is not installed (e.g. running from source without pip install -e .)
    __version__ = "0.0.0-dev"

# 2. Expose the Main Function
from .cli import fetch_snp_matrix

# 3. Define Public API
__all__ = ["fetch_snp_matrix", "__version__"]
