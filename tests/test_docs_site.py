"""The docs site publishes without the private planning files, and the workflow is safe."""

import fnmatch
from pathlib import Path
from typing import Any

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
MKDOCS = ROOT / "mkdocs.yml"
RELEASE = ROOT / ".github" / "workflows" / "release.yml"
BUILD_JOB = "docs"
DEPLOY_JOB = "docs-deploy"
PUBLISH_JOBS = ["testpypi", "pypi"]
DEPLOY_PERMISSIONS = {"contents": "read", "pages": "write", "id-token": "write"}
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
def test_site_has_a_version_switcher_and_urls() -> None:
    # Arrange
    config = load_mkdocs()

    # Act
    provider = config["extra"]["version"]["provider"]

    # Assert
    assert provider == "mike"
    assert config["site_url"] == "https://bahlolab.github.io/pylinkdatagen/"
    assert config["repo_url"] == "https://github.com/bahlolab/pylinkdatagen"


def test_only_the_release_jobs_have_write_permissions() -> None:
    # Arrange
    workflow = yaml.safe_load(RELEASE.read_text())

    # Act
    jobs = workflow["jobs"]
    writers = {
        name: {k: v for k, v in job.get("permissions", {}).items() if v == "write"}
        for name, job in jobs.items()
    }

    # Assert
    assert workflow["permissions"] == {}
    assert jobs[DEPLOY_JOB]["permissions"] == DEPLOY_PERMISSIONS
    assert jobs[BUILD_JOB]["permissions"] == {"contents": "write"}
    assert writers["draft"] == {"contents": "write"}
    assert set(jobs) == {"draft", BUILD_JOB, DEPLOY_JOB, *PUBLISH_JOBS}
    for name in PUBLISH_JOBS:
        assert writers[name] == {"id-token": "write"}


def test_the_job_that_builds_the_site_holds_no_token_permission() -> None:
    # Arrange
    jobs = yaml.safe_load(RELEASE.read_text())["jobs"]

    # Act
    build = jobs[BUILD_JOB]
    deploy = jobs[DEPLOY_JOB]

    # Assert
    assert "id-token" not in build["permissions"]
    assert "environment" not in build
    assert deploy["needs"] == BUILD_JOB
    # The deploy job runs no project code: it checks out the static site and deploys it.
    assert [step.get("uses", "").split("@")[0] for step in deploy["steps"]] == [
        "actions/checkout",
        "actions/upload-pages-artifact",
        "actions/deploy-pages",
    ]


def test_deploy_takes_the_newest_gh_pages_and_the_push_runs_no_hook() -> None:
    # Arrange
    jobs = yaml.safe_load(RELEASE.read_text())["jobs"]

    # Act
    checkout = jobs[DEPLOY_JOB]["steps"][0]["with"]
    push = next(
        s["run"]
        for s in jobs[BUILD_JOB]["steps"]
        if "x-access-token" in s.get("run", "")
    )

    # Assert
    # A rerun of an older deploy then never takes later versions off the site.
    assert checkout["ref"] == "gh-pages"
    assert checkout["persist-credentials"] is False
    assert "-c core.hooksPath=/dev/null push" in push


def test_every_workflow_job_declares_its_permissions() -> None:
    # Arrange
    workflows = sorted((ROOT / ".github" / "workflows").glob("*.yml"))

    # Act
    missing = []
    for path in workflows:
        workflow = yaml.safe_load(path.read_text())
        for name, job in workflow["jobs"].items():
            if "permissions" not in job and "permissions" not in workflow:
                missing.append(f"{path.name}:{name}")

    # Assert
    assert not missing


def test_docs_jobs_deploy_with_the_github_pages_environment() -> None:
    # Arrange
    jobs = yaml.safe_load(RELEASE.read_text())["jobs"]

    # Act
    environment = jobs[DEPLOY_JOB]["environment"]["name"]
    steps = "\n".join(
        str(step.get("run", step.get("uses", "")))
        for name in (BUILD_JOB, DEPLOY_JOB)
        for step in jobs[name]["steps"]
    )

    # Assert
    assert environment == "github-pages"
    assert 'mike deploy --update-aliases "${TAG#v}" latest' in steps
    assert "mike set-default latest" in steps
    assert "actions/upload-pages-artifact@" in steps
    assert "actions/deploy-pages@" in steps


def test_docs_job_runs_only_when_a_release_is_published() -> None:
    # Arrange
    workflow = yaml.safe_load(RELEASE.read_text())

    # Act
    # YAML 1.1 reads the key `on` as the boolean True.
    triggers = workflow.get("on", workflow.get(True))
    jobs = workflow["jobs"]

    # Assert
    assert triggers["release"] == {"types": ["released"]}
    assert jobs[BUILD_JOB]["if"] == (
        "github.event_name == 'release' && !github.event.release.prerelease"
    )
    assert jobs["draft"]["if"] == "github.event_name == 'push'"
    assert jobs[BUILD_JOB]["env"]["TAG"] == "${{ github.event.release.tag_name }}"


def test_release_and_tag_runs_wait_in_separate_queues() -> None:
    # Arrange
    workflow = yaml.safe_load(RELEASE.read_text())

    # Act
    group = workflow["concurrency"]["group"]

    # Assert
    # A queue holds one waiting run, so a shared queue lets a tag push cancel a docs run.
    assert "${{ github.event_name }}" in group
    assert "${{ github.ref_name }}" in group
    assert workflow["concurrency"]["cancel-in-progress"] is False


def test_docs_job_moves_latest_only_for_the_highest_stable_release() -> None:
    # Arrange
    job = yaml.safe_load(RELEASE.read_text())["jobs"][BUILD_JOB]
    steps = {s["name"]: s for s in job["steps"] if "name" in s}
    find = steps["Find the highest published stable release"]["run"]
    build = steps["Build this version and add it to gh-pages"]["run"]

    # Act
    guarded = build.index('[ "$TAG" = "$HIGHEST" ]')
    otherwise = build.index("else")

    # Assert
    assert "gh release list --exclude-drafts --exclude-pre-releases" in find
    assert "published=$(gh release list" in find
    assert '"$published" "$TAG"' in find
    assert "sort -V" in find
    assert "git ls-remote --tags" not in find
    assert build.index("--update-aliases") > guarded
    assert build.index("mike set-default latest") > guarded
    assert build.rindex('mike deploy "${TAG#v}"') > otherwise
    # The first deploy of an older version still gets a default.
    assert build.index('mike set-default "${TAG#v}"') > otherwise
    assert build.index('[ "$FIRST" = true ]') > otherwise


def test_the_token_is_set_only_on_the_steps_that_call_github() -> None:
    # Arrange
    job = yaml.safe_load(RELEASE.read_text())["jobs"][BUILD_JOB]

    # Act
    with_token = [s["name"] for s in job["steps"] if "GH_TOKEN" in s.get("env", {})]

    # Assert
    assert "GH_TOKEN" not in job["env"]
    assert with_token == [
        "Find the highest published stable release",
        "Push gh-pages",
    ]


def release_steps(job: dict[str, Any]) -> str:
    return "\n".join(str(s.get("run", s.get("uses", ""))) for s in job["steps"])


def test_publish_jobs_run_only_for_a_released_stable_release() -> None:
    # Arrange
    jobs = yaml.safe_load(RELEASE.read_text())["jobs"]

    # Act
    guards = {name: jobs[name]["if"] for name in PUBLISH_JOBS}

    # Assert
    stable = "github.event_name == 'release' && !github.event.release.prerelease"
    # The pypi job also waits for its reviewer after a failed trial on TestPyPI.
    assert guards == {
        "testpypi": stable,
        "pypi": "${{ !cancelled() && " + stable + " }}",
    }
    assert jobs["pypi"]["needs"] == "testpypi"
    assert jobs["pypi"]["environment"]["name"] == "pypi"
    assert jobs["testpypi"].get("needs") is None


def test_publish_jobs_use_trusted_publishing_with_their_own_environment() -> None:
    # Arrange
    jobs = yaml.safe_load(RELEASE.read_text())["jobs"]

    # Act
    permissions = {name: jobs[name]["permissions"] for name in PUBLISH_JOBS}
    environments = {name: jobs[name]["environment"]["name"] for name in PUBLISH_JOBS}
    uploads = {
        name: [
            s
            for s in jobs[name]["steps"]
            if s.get("uses", "").startswith("pypa/gh-action-pypi-publish@")
        ]
        for name in PUBLISH_JOBS
    }

    # Assert
    for name in PUBLISH_JOBS:
        assert permissions[name] == {"contents": "read", "id-token": "write"}
        assert len(uploads[name]) == 1
        assert "password" not in uploads[name][0].get("with", {})
        assert "secrets." not in str(jobs[name])
    assert environments == {"testpypi": "testpypi", "pypi": "pypi"}
    assert (
        uploads["testpypi"][0]["with"]["repository-url"]
        == "https://test.pypi.org/legacy/"
    )
    assert "repository-url" not in uploads["pypi"][0]["with"]


def test_publish_jobs_upload_the_files_the_draft_job_built() -> None:
    # Arrange
    jobs = yaml.safe_load(RELEASE.read_text())["jobs"]

    # Act
    draft = release_steps(jobs["draft"])
    published = {name: release_steps(jobs[name]) for name in PUBLISH_JOBS}

    # Assert
    assert "SHA256SUMS" in draft
    assert "gh release upload" in draft
    for steps in published.values():
        assert "uv build" not in steps
        assert "actions/checkout" not in steps
        assert 'gh release download "$TAG"' in steps
        assert "sha256sum --strict -c SHA256SUMS" in steps
        assert 'test -f "pylinkdatagen-${TAG#v}.tar.gz"' in steps
        assert './pylinkdatagen-"${TAG#v}"-*.whl' in steps
        assert steps.index("sha256sum") < steps.index("pypa/gh-action-pypi-publish@")


def test_no_package_code_runs_in_a_job_that_holds_the_upload_token() -> None:
    # Arrange
    jobs = yaml.safe_load(RELEASE.read_text())["jobs"]

    # Act
    draft = release_steps(jobs["draft"])
    published = {name: release_steps(jobs[name]) for name in PUBLISH_JOBS}

    # Assert
    # The draft job installs the wheel and checks the version that it prints.
    assert "uvx --isolated --from ./dist/*.whl linkdatagen --version" in draft
    assert "id-token" not in jobs["draft"]["permissions"]
    for steps in published.values():
        assert "uvx" not in steps
        assert "uv run" not in steps
        assert "setup-uv" not in steps
        assert "linkdatagen --version" not in steps


def step_named(job: dict[str, Any], name: str) -> dict[str, Any]:
    return next(s for s in job["steps"] if s.get("name") == name)


def test_draft_job_lists_the_commit_it_built_from() -> None:
    # Arrange
    jobs = yaml.safe_load(RELEASE.read_text())["jobs"]

    # Act
    listing = step_named(jobs["draft"], "List the SHA-256 of the package files")["run"]
    attach = step_named(jobs["draft"], "Attach the package files to the draft")["run"]

    # Assert
    assert "git rev-parse HEAD > COMMIT" in listing
    assert "sha256sum -- *.tar.gz *.whl COMMIT" in listing
    assert "dist/COMMIT" in attach
    assert "dist/SHA256SUMS" in attach


@pytest.mark.parametrize("name", PUBLISH_JOBS)
def test_publish_job_uploads_only_files_from_the_commit_of_the_tag(name: str) -> None:
    # Arrange
    job = yaml.safe_load(RELEASE.read_text())["jobs"][name]

    # Act
    check = step_named(job, "Make sure that the files come from the commit of the tag")
    steps = job["steps"]
    upload = next(
        s for s in steps if s.get("uses", "").startswith("pypa/gh-action-pypi-publish@")
    )

    # Assert
    assert 'gh api "repos/$GH_REPO/commits/$TAG" --jq .sha' in check["run"]
    assert "exit 1" in check["run"]
    # Only the sdist and the wheel go to the upload folder, not COMMIT or SHA256SUMS.
    assert "cp release/*.tar.gz release/*.whl dist/" in check["run"]
    assert upload["with"]["packages-dir"] == "dist"
    assert steps.index(check) < steps.index(upload)


@pytest.mark.parametrize("name", PUBLISH_JOBS)
def test_publish_job_leaves_out_files_that_the_index_holds(name: str) -> None:
    # Arrange
    job = yaml.safe_load(RELEASE.read_text())["jobs"][name]

    # Act
    index = step_named(job, "Leave out the files that the index holds already")
    upload = next(
        s
        for s in job["steps"]
        if s.get("uses", "").startswith("pypa/gh-action-pypi-publish@")
    )

    # Assert
    # A rerun after a partial upload sends only the missing files, and a file that
    # the index holds with another SHA-256 stops the job.
    assert ".digests.sha256" in index["run"]
    assert "with another SHA-256" in index["run"]
    assert 'rm "$file"' in index["run"]
    assert upload["if"] == "steps.index.outputs.upload == 'true'"
    assert "skip-existing" not in upload["with"]
    assert job["steps"].index(index) < job["steps"].index(upload)


def test_a_testpypi_mismatch_warns_and_a_pypi_mismatch_stops() -> None:
    # Arrange
    jobs = yaml.safe_load(RELEASE.read_text())["jobs"]

    # Act
    modes = {name: jobs[name]["env"]["OTHER_SHA256"] for name in PUBLISH_JOBS}
    index = step_named(
        jobs["testpypi"], "Leave out the files that the index holds already"
    )

    # Assert
    # An old trial upload on TestPyPI must never keep a release off PyPI.
    assert modes == {"testpypi": "warn", "pypi": "stop"}
    assert '[ "$OTHER_SHA256" = warn ]' in index["run"]
    assert "::warning::" in index["run"]
