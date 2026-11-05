def tool_version() -> str:
    """`linkdatagen <version>`, as outputs record the tool."""
    from importlib.metadata import version

    return f"linkdatagen {version('pylinkdatagen')}"


def main() -> None:
    import sys

    from pylinkdatagen.cli import app
    from pylinkdatagen.errors import InputError

    try:
        app()
    except InputError as error:
        print(f"Error: {error}", file=sys.stderr)
        sys.exit(1)
