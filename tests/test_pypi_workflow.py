"""The PyPI workflow builds once without a token and uploads with trusted publishing."""

from pathlib import Path
from typing import Any

import yaml

ROOT = Path(__file__).resolve().parents[1]
PYPI = ROOT / ".github" / "workflows" / "pypi.yml"
UPLOAD_JOBS = ["testpypi", "pypi"]
PUBLISH_ACTION = "pypa/gh-action-pypi-publish"


def load_workflow() -> dict[str, Any]:
    workflow = yaml.safe_load(PYPI.read_text())
    # YAML 1.1 reads the key `on` as the boolean True.
    workflow["on"] = workflow.pop(True)
    return workflow


def actions(job: dict[str, Any]) -> list[str]:
    return [step.get("uses", "run").split("@")[0] for step in job["steps"]]


def test_workflow_runs_only_for_a_published_stable_release() -> None:
    # Arrange
    workflow = load_workflow()

    # Act
    jobs = workflow["jobs"]

    # Assert
    assert workflow["on"] == {"release": {"types": ["released"]}}
    assert jobs["build"]["if"] == "${{ !github.event.release.prerelease }}"
    # A second run for the tag cancels a run that still waits for its reviewer.
    assert workflow["concurrency"] == {
        "group": "pypi-${{ github.event.release.tag_name }}",
        "cancel-in-progress": True,
    }
    # A skipped build skips the jobs that need it.
    assert jobs["testpypi"]["needs"] == "build"
    assert jobs["pypi"]["needs"] == "testpypi"


def test_build_job_holds_no_upload_token_and_checks_the_version() -> None:
    # Arrange
    workflow = load_workflow()

    # Act
    build = workflow["jobs"]["build"]
    runs = "\n".join(step.get("run", "") for step in build["steps"])

    # Assert
    assert workflow["permissions"] == {}
    assert build["permissions"] == {"contents": "read"}
    assert "environment" not in build
    assert "uv build" in runs
    assert "twine@7.0.0 check --strict" in runs
    assert 'if [ "$printed" != "linkdatagen ${TAG#v}" ]' in runs
    # The full tag ref by name, so a rerun after the tag moved builds the new commit,
    # and a branch with the name of the tag is never taken.
    assert build["steps"][0]["with"] == {
        "ref": "${{ github.ref }}",
        "persist-credentials": False,
    }
    assert 'if [ "$head" != "$GITHUB_SHA" ]' in runs
    assert build["steps"][2]["with"] == {"enable-cache": False}
    # The artifact is uploaded straight after the build, before any check installs code.
    order = [
        step.get("run", step.get("uses", "")).split("@")[0] for step in build["steps"]
    ]
    assert order.index("actions/upload-artifact") == order.index("uv build") + 1


def test_upload_jobs_use_trusted_publishing_and_run_no_package_code() -> None:
    # Arrange
    jobs = load_workflow()["jobs"]

    # Act
    permissions = {name: jobs[name]["permissions"] for name in UPLOAD_JOBS}
    environments = {name: jobs[name]["environment"]["name"] for name in UPLOAD_JOBS}

    # Assert
    assert permissions == {name: {"id-token": "write"} for name in UPLOAD_JOBS}
    assert environments == {"testpypi": "testpypi", "pypi": "pypi"}
    for name in UPLOAD_JOBS:
        # Both jobs send the one build of the build job, and run nothing else.
        assert actions(jobs[name]) == ["actions/download-artifact", PUBLISH_ACTION]
        assert jobs[name]["steps"][0]["with"]["name"] == "dist"
        assert "secrets." not in str(jobs[name])
        assert "password" not in str(jobs[name])


def test_testpypi_skips_a_held_file_and_pypi_stops_on_one() -> None:
    # Arrange
    jobs = load_workflow()["jobs"]

    # Act
    trial = jobs["testpypi"]["steps"][1].get("with", {})
    real = jobs["pypi"]["steps"][1].get("with", {})

    # Assert
    assert trial == {
        "repository-url": "https://test.pypi.org/legacy/",
        "skip-existing": True,
    }
    # The default index is PyPI, and a file that it holds already is an error, so a
    # passed run always means that PyPI has this build.
    assert real == {}
