import subprocess
import sys
from importlib.metadata import version

from typer.testing import CliRunner

from pylinkdatagen.cli import app

runner = CliRunner()


def test_version_prints_package_version():
    # Act
    result = runner.invoke(app, ["--version"])

    # Assert
    assert result.exit_code == 0, result.output
    assert result.output.strip() == f"linkdatagen {version('pylinkdatagen')}"


def test_help_describes_tool():
    # Act
    result = runner.invoke(app, ["--help"])

    # Assert
    assert result.exit_code == 0, result.output
    assert "linkage analysis" in result.output


def test_cli_imports_without_numpy_or_polars() -> None:
    # Arrange
    code = (
        "import sys, pylinkdatagen.cli; "
        "print(sorted({'numpy', 'polars'} & set(sys.modules)))"
    )

    # Act
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )

    # Assert
    assert result.stdout.strip() == "[]"
