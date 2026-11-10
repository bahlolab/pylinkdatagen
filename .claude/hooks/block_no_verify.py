#!/usr/bin/env -S uv run --no-project --quiet python
"""PreToolUse hook for Bash: refuse git commits and pushes that skip the pre-commit hooks.

Reads the hook payload on stdin. Exits 2 (block, stderr shown to Claude) when a
`git commit` uses `--no-verify` or `-n`, when a `git push` uses `--no-verify`, or
when either disables hooks through `-c core.hooksPath=...`. Exits 0 otherwise.
"""

import json
import re
import shlex
import sys

MESSAGE = (
    "Blocked: the pre-commit hooks must run; fix the failure they report "
    "instead of skipping verification."
)
SHELLS = {"sh", "bash", "zsh", "dash"}
SEPARATORS = {";", "&", "&&", "|", "||", "|&", "(", ")", "\n"}
# git global options that consume the next token as their value.
GIT_GLOBAL_WITH_VALUE = {
    "-C",
    "-c",
    "--git-dir",
    "--work-tree",
    "--namespace",
    "--exec-path",
}
# git commit short options that take a value (attached or as the next token).
COMMIT_SHORT_WITH_VALUE = set("mFCctS")
COMMIT_LONG_WITH_VALUE = {
    "--message",
    "--file",
    "--reuse-message",
    "--reedit-message",
    "--fixup",
    "--squash",
    "--author",
    "--date",
    "--template",
    "--cleanup",
    "--pathspec-from-file",
    "--trailer",
}
HEREDOC = re.compile(r"<<-?\s*(['\"]?)(\w+)\1[^\n]*\n.*?\n\s*\2\s*(?:\n|$)", re.DOTALL)
ASSIGNMENT = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*=")


def read_command() -> str:
    """Return the Bash command from the hook payload, or an empty string."""
    try:
        payload = json.load(sys.stdin)
    except json.JSONDecodeError:
        return ""
    return str(payload.get("tool_input", {}).get("command", ""))


def strip_heredocs(command: str) -> str:
    """Drop heredoc bodies so commit message text is not read as options."""
    return HEREDOC.sub("\n", command)


def tokenize(command: str) -> list[str]:
    """Split a shell command into words and control operators, newlines included."""
    lexer = shlex.shlex(command, posix=True, punctuation_chars=";&|()<>\n")
    lexer.whitespace = " \t\r"
    lexer.whitespace_split = True
    try:
        return list(lexer)
    except ValueError:
        return command.split()


def split_segments(tokens: list[str]) -> list[list[str]]:
    """Group tokens into simple commands separated by control operators."""
    segments: list[list[str]] = [[]]
    for token in tokens:
        if token in SEPARATORS:
            segments.append([])
        else:
            segments[-1].append(token)
    return [segment for segment in segments if segment]


def is_long_prefix(token: str, option: str) -> bool:
    """True when token is git's unambiguous abbreviation of the long option."""
    return len(token) >= len("--no-v") and option.startswith(token)


def disables_hooks_by_config(config: str) -> bool:
    """True when a `-c key=value` setting points core.hooksPath elsewhere."""
    return config.lower().startswith("core.hookspath")


def commit_skips_verify(args: list[str]) -> bool:
    """True when `git commit` arguments include --no-verify or -n."""
    expect_value = False
    for arg in args:
        if expect_value:
            expect_value = False
            continue
        if arg == "--":
            return False
        if arg.startswith("--"):
            name = arg.split("=", 1)[0]
            if is_long_prefix(name, "--no-verify"):
                return True
            expect_value = name in COMMIT_LONG_WITH_VALUE and "=" not in arg
            continue
        if arg.startswith("-") and len(arg) > 1:
            for index, flag in enumerate(arg[1:], start=1):
                if flag == "n":
                    return True
                if flag in COMMIT_SHORT_WITH_VALUE:
                    expect_value = index == len(arg) - 1 and flag != "S"
                    break
    return False


def push_skips_verify(args: list[str]) -> bool:
    """True when `git push` arguments include --no-verify."""
    for arg in args:
        if arg == "--":
            return False
        if arg.startswith("--") and is_long_prefix(arg.split("=", 1)[0], "--no-verify"):
            return True
    return False


def git_skips_verify(args: list[str]) -> bool:
    """Inspect the arguments after `git` for a commit or push that skips hooks."""
    configs: list[str] = []
    index = 0
    while index < len(args) and args[index].startswith("-"):
        option = args[index]
        if option in GIT_GLOBAL_WITH_VALUE and index + 1 < len(args):
            if option == "-c":
                configs.append(args[index + 1])
            index += 2
            continue
        index += 1
    if index >= len(args):
        return False
    subcommand, rest = args[index], args[index + 1 :]
    if subcommand not in {"commit", "push"}:
        return False
    if any(disables_hooks_by_config(config) for config in configs):
        return True
    return (
        commit_skips_verify(rest) if subcommand == "commit" else push_skips_verify(rest)
    )


def segment_skips_verify(words: list[str]) -> bool:
    """Check one simple command, following `sh -c '...'` into its script."""
    while words and (
        ASSIGNMENT.match(words[0]) or words[0] in {"env", "command", "exec"}
    ):
        words = words[1:]
    if not words:
        return False
    program = words[0].rsplit("/", 1)[-1]
    if program == "git":
        return git_skips_verify(words[1:])
    if program in SHELLS and "-c" in words[:-1]:
        return command_skips_verify(words[words.index("-c") + 1])
    return False


def command_skips_verify(command: str) -> bool:
    """True when any simple command in the shell text skips git hooks."""
    tokens = tokenize(strip_heredocs(command))
    return any(segment_skips_verify(segment) for segment in split_segments(tokens))


def main() -> int:
    """Exit 2 with a message when the command would skip verification."""
    if command_skips_verify(read_command()):
        print(MESSAGE, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
