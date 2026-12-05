"""Publish a complete file after its writer succeeds."""

from contextlib import contextmanager
from pathlib import Path
from tempfile import NamedTemporaryFile


@contextmanager
def temporary_output(destination: str | Path):
    """Keep the original file if a writer fails partway through an export."""
    path = Path(destination)
    with NamedTemporaryFile(dir=path.parent, suffix=path.suffix, delete=False) as out:
        temporary = Path(out.name)
    try:
        yield temporary
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
