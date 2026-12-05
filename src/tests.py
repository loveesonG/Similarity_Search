"""Backward-compatibility shim.

All tests import from ``src.tests``; this module re-exports every public symbol
from the new sub-modules so those imports continue to work unchanged.
"""
from __future__ import annotations

# Config & constants
from src.config import (  # noqa: F401
    MISSING_VALUE,
    SUPPORTED_DB_EXTENSIONS,
    QUERY_OUTPUT_COLUMNS,
    RESULT_OUTPUT_COLUMNS,
    SMILES_COLUMN_CANDIDATES,
    ID_COLUMN_CANDIDATES,
    TARGET_COLUMN_CANDIDATES,
    _CONFIG,
)

# Dataclasses / models
from src.models import (  # noqa: F401
    QueryEntry,
    SerializedQueryEntry,
    SearchRecord,
    DatabaseFileEntry,
)

# Utilities
from src.utils import (  # noqa: F401
    normalize_value,
    detect_encoding,
    parse_target_uniprots,
    ensure_parent,
    pick_column,
    load_tabular_header,
    infer_delimiter,
    iter_dict_rows,
    build_source_fields,
)

# Fingerprint
from src.fingerprint import (  # noqa: F401
    MORGAN_FINGERPRINT_GENERATOR,
    RDKIT_IMPORT_ERROR,
    ensure_rdkit_available,
    molecule_to_fingerprint,
)

# File I/O
from src.data_io import (  # noqa: F401
    iter_smi_records,
    iter_tabular_records,
    iter_database_records,
    collect_database_files,
    load_queries,
    prepare_query_files,
)

# Search
import src.search as _search_mod  # noqa: F401 — kept for __getattr__ live-lookup below
from src.search import (  # noqa: F401
    _worker_init,
    _search_file_worker,
    _search_chunk_worker,
    _serialize_query_entry,
    run_similarity_search,
    run_similarity_search_parallel,
)


def __getattr__(name: str):
    # Forward live attribute lookups to src.search so that mutable module-level
    # globals (e.g. _WORKER_QUERY_DATA) are always read from the authoritative
    # module rather than a stale copy bound at import time.
    if hasattr(_search_mod, name):
        return getattr(_search_mod, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


# CLI helpers
from src.cli import (  # noqa: F401
    parse_args,
    configure_logging,
    resolve_query_files,
)


def main(argv=None) -> int:  # noqa: ANN001
    """Delegate to the root-level main.py entry point."""
    from main import main as _main
    return _main(argv)
