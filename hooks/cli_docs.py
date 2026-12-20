"""Render `::: linkdatagen <command path>` lines as CLI reference tables, and
`::: enum <module>.<Class>` lines as a table of a DescribedEnum's values.

mkdocs-click and mkdocs-typer2 cannot read typer >= 0.27 commands, whose
click is vendored, so this hook renders the help in the same layout. From
typer 0.29 a parameter's type is its annotation (`type_descriptor`), with
bounds in `min` and `max`, not a click parameter type.
"""

import enum
import importlib
import posixpath
import re
from pathlib import Path
from typing import Any, get_args, get_origin

import typer
from typer._click import Command, Context
from typer._display import describe_number_range
from typer.core import TyperArgument, TyperOption

from pylinkdatagen.cli import app

DIRECTIVE = re.compile(r"^::: (linkdatagen(?: [\w-]+)*)\s*$", re.MULTILINE)
ENUM_DIRECTIVE = re.compile(r"^::: enum ([\w.]+)\s*$", re.MULTILINE)


def on_page_markdown(markdown: str, page: Any, **kwargs: Any) -> str:
    markdown = ENUM_DIRECTIVE.sub(lambda m: render_enum(m.group(1)), markdown)
    return DIRECTIVE.sub(lambda m: render(m.group(1), page.file.src_uri), markdown)


def render_enum(dotted: str) -> str:
    module, name = dotted.rsplit(".", 1)
    members = getattr(importlib.import_module(module), name)
    rows = [[f"`{member}`", member.description] for member in members]
    return "\n".join(table(None, ["Value", "Meaning"], rows))


def resolve(path: str) -> Command:
    command = typer.main.get_command(app)
    for name in path.split()[1:]:
        # Only groups have subcommands, but typer's vendored click exposes no Group
        # type to narrow to, so read the attribute dynamically.
        command = getattr(command, "commands")[name]  # noqa: B009
    return command


def page_uri(path: str) -> str:
    parts = path.split()[1:]
    return "cli/" + "/".join(parts) + ".md" if parts else "index.md"


def render(path: str, src_uri: str) -> str:
    command = resolve(path)
    ctx = Context(command, info_name=path)
    usage = " ".join([path, *command.collect_usage_pieces(ctx)])
    params = [p for p in command.params if not getattr(p, "hidden", False)]
    arguments = [p for p in params if isinstance(p, TyperArgument)]
    options = [p for p in params if isinstance(p, TyperOption)]
    lines = [command.help or "", "", "**Usage:**", "", "```text", usage, "```", ""]
    if arguments:
        lines += table(
            "Arguments", ["Name", "Type", "Description"], map(argument_row, arguments)
        )
    if options:
        lines += table(
            "Options",
            ["Name", "Type", "Description", "Default"],
            map(option_row, options),
        )
    subcommands = getattr(command, "commands", {})
    if subcommands:
        here = posixpath.dirname(src_uri)
        rows = [
            [
                f"[`{name}`]({posixpath.relpath(page_uri(f'{path} {name}'), here)})",
                sub.get_short_help_str(limit=200),
            ]
            for name, sub in subcommands.items()
        ]
        lines += table("Commands", ["Name", "Description"], rows)
    return "\n".join(lines)


CODE_SPAN = re.compile(r"(`+)(?:(?!\1).)+?\1|([<>])")


def escape_cell(cell: str) -> str:
    """Escape `|` and, outside code spans, `<` and `>` so they show as text."""
    angle = {"<": "&lt;", ">": "&gt;"}
    text = CODE_SPAN.sub(
        lambda m: angle[m.group(2)] if m.group(2) else m.group(0), cell
    )
    return text.replace("|", "\\|")


def table(title: str | None, header: list[str], rows: Any) -> list[str]:
    out = [f"**{title}:**", ""] if title else []
    out.append("| " + " | ".join(header) + " |")
    out.append("|" + " --- |" * len(header))
    out += ["| " + " | ".join(escape_cell(cell) for cell in row) + " |" for row in rows]
    return [*out, ""]


def argument_row(param: TyperArgument) -> list[str]:
    return [f"`{param.name}`", type_name(param), help_text(param)]


def option_row(param: TyperOption) -> list[str]:
    names = ", ".join(f"`{opt}`" for opt in [*param.opts, *param.secondary_opts])
    return [names, type_name(param), help_text(param), default(param)]


def help_text(param: TyperArgument | TyperOption) -> str:
    return param.help or ""


# Names for the annotations the CLI uses, as click's parameter types named them.
TYPE_NAMES: dict[Any, str] = {
    bool: "boolean",
    int: "integer",
    float: "float",
    str: "str",
    Path: "path",
}


def type_name(param: TyperArgument | TyperOption) -> str:
    descriptor = param.type_descriptor
    if descriptor.choices:
        values = [getattr(c, "value", c) for c in descriptor.choices]
        return "choice (" + " | ".join(f"`{v}`" for v in values) + ")"
    annotation = descriptor.annotation
    if get_origin(annotation) is list:
        (annotation,) = get_args(annotation)
    name = TYPE_NAMES.get(annotation, getattr(annotation, "__name__", "text"))
    if bounds := describe_number_range(param.min, param.max):
        return f"{name} (`{bounds}`)"
    return name


def default(param: TyperArgument | TyperOption) -> str:
    if param.required:
        return "required"
    value = param.default
    if value is None or value == []:
        return ""
    if isinstance(value, enum.Enum):
        value = value.value
    return f"`{value}`"
