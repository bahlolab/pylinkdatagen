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
