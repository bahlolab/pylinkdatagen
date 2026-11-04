"""linkdatagen command line interface."""

from importlib.metadata import version
from typing import Annotated

import typer

app = typer.Typer(no_args_is_help=True, add_completion=False)


def show_version(value: bool) -> None:
    """Print the package version and exit."""
    if value:
        typer.echo(f"linkdatagen {version('pylinkdatagen')}")
        raise typer.Exit()


@app.callback()
def linkdatagen(
    version: Annotated[
        bool,
        typer.Option(
            "--version",
            callback=show_version,
            is_eager=True,
            help="Show the version and exit.",
        ),
    ] = False,
) -> None:
    """Prepare family SNP genotypes for linkage analysis."""
