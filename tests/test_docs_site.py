"""The docs site publishes without the private planning files, and the workflow is safe."""

import fnmatch
from pathlib import Path
from typing import Any

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
MKDOCS = ROOT / "mkdocs.yml"
WORKFLOWS = ROOT / ".github" / "workflows"
DOCS = WORKFLOWS / "docs.yml"
RELEASE = WORKFLOWS / "release.yml"
PRIVATE_EXAMPLES = [
    "design.md",
    "design-notes.md",
    "tasks.md",
    "readiness.md",
    "readiness-m1.md",
]


def load_mkdocs() -> dict[str, Any]:
    # The file has no custom tags, so the safe loader reads it whole.
    return yaml.safe_load(MKDOCS.read_text())


def gitignored_docs_patterns() -> list[str]:
    lines = (ROOT / ".gitignore").read_text().splitlines()
    return [
        line.removeprefix("docs/")
        for line in lines
        if line.startswith("docs/") and "/" not in line[5:]
    ]


@pytest.mark.docs
@pytest.mark.parametrize("name", PRIVATE_EXAMPLES)
def test_exclude_docs_covers_private_planning_files(name: str) -> None:
    # Arrange
    patterns = load_mkdocs()["exclude_docs"].split()

    # Act
    excluded = any(fnmatch.fnmatch(name, pattern) for pattern in patterns)

    # Assert
    assert excluded, f"docs/{name} would be published"


@pytest.mark.docs
def test_exclude_docs_lists_every_gitignored_docs_pattern() -> None:
    # Arrange
    patterns = set(load_mkdocs()["exclude_docs"].split())

    # Act
    ignored = gitignored_docs_patterns()

    # Assert
    assert ignored, "no docs/ patterns found in .gitignore"
    assert not [p for p in ignored if p not in patterns]


def nav_files(node: Any) -> list[str]:
    if isinstance(node, str):
        return [node]
    if isinstance(node, list):
        return [f for item in node for f in nav_files(item)]
    return [f for value in node.values() for f in nav_files(value)]


@pytest.mark.docs
def test_nav_names_no_private_file() -> None:
    # Arrange
    patterns = load_mkdocs()["exclude_docs"].split()

    # Act
    named = [
        f
        for f in nav_files(load_mkdocs()["nav"])
        if any(fnmatch.fnmatch(f, p) for p in patterns)
    ]

    # Assert
    assert not named


@pytest.mark.docs
def test_site_has_its_urls_and_one_version() -> None:
    # Arrange
    config = load_mkdocs()

    # Act
    version = config.get("extra", {}).get("version")

    # Assert
    assert config["site_url"] == "https://bahlolab.github.io/pylinkdatagen/"
    assert config["repo_url"] == "https://github.com/bahlolab/pylinkdatagen"
    # The site holds the docs of the latest release only, so it has no version switcher.
    assert version is None


def load_workflow(path: Path) -> dict[str, Any]:
    workflow = yaml.safe_load(path.read_text())
    # YAML 1.1 reads the key `on` as the boolean True.
    workflow["on"] = workflow.pop(True)
    return workflow


def step_text(job: dict[str, Any]) -> str:
    return "\n".join(str(s.get("run", s.get("uses", ""))) for s in job["steps"])


def test_every_workflow_job_declares_its_permissions() -> None:
    # Arrange
    workflows = sorted(WORKFLOWS.glob("*.yml"))

    # Act
    missing = []
    for path in workflows:
        workflow = yaml.safe_load(path.read_text())
        for name, job in workflow["jobs"].items():
            if "permissions" not in job and "permissions" not in workflow:
                missing.append(f"{path.name}:{name}")

    # Assert
    assert not missing


def test_release_workflow_only_drafts_the_release_on_a_tag_push() -> None:
    # Arrange
    workflow = load_workflow(RELEASE)

    # Act
    jobs = workflow["jobs"]

    # Assert
    assert workflow["on"] == {"push": {"tags": ["v*"]}}
    assert list(jobs) == ["draft"]
    assert jobs["draft"]["permissions"] == {"contents": "write"}


def test_docs_workflow_runs_for_a_published_stable_release_or_by_hand() -> None:
    # Arrange
    workflow = load_workflow(DOCS)

    # Act
    triggers = workflow["on"]
    build = workflow["jobs"]["build"]

    # Assert
    assert triggers == {"release": {"types": ["released"]}, "workflow_dispatch": None}
    assert build["if"] == "${{ !github.event.release.prerelease }}"
    assert workflow["concurrency"] == {
        "group": "docs-site",
        "cancel-in-progress": False,
    }


def test_docs_build_job_reads_only_and_builds_from_the_lock() -> None:
    # Arrange
    workflow = load_workflow(DOCS)

    # Act
    build = workflow["jobs"]["build"]
    steps = step_text(build)

    # Assert
    assert workflow["permissions"] == {}
    assert build["permissions"] == {"contents": "read"}
    assert "environment" not in build
    assert "uv run --locked --no-dev --group docs" in steps
    assert "mkdocs build --strict" in steps
    assert "actions/upload-pages-artifact@" in steps
    assert "GH_TOKEN" not in str(build)
    checkout = build["steps"][0]
    assert checkout["uses"].startswith("actions/checkout@")
    assert checkout["with"] == {
        # The full ref by name, so a rerun after the tag moved builds the new commit,
        # and a branch with the name of the tag is never taken.
        "ref": "${{ github.ref }}",
        "persist-credentials": False,
    }
    assert build["steps"][1]["with"] == {"enable-cache": False}


def test_docs_deploy_job_alone_holds_the_pages_token_and_runs_no_project_code() -> None:
    # Arrange
    workflow = load_workflow(DOCS)

    # Act
    deploy = workflow["jobs"]["deploy"]

    # Assert
    assert list(workflow["jobs"]) == ["build", "deploy"]
    assert deploy["needs"] == "build"
    assert deploy["permissions"] == {"pages": "write", "id-token": "write"}
    assert deploy["environment"]["name"] == "github-pages"
    assert [s.get("uses", "").split("@")[0] for s in deploy["steps"]] == [
        "actions/deploy-pages"
    ]
