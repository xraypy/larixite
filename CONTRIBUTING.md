# Contributing to larixite

Thank you for your interest in larixite! Bug reports, ideas, documentation and code are all welcome.

## First open an issue

**Before writing any code, open an [issue](https://github.com/xraypy/larixite/issues)**, for a bug as well as for a new
feature, and discuss it there with the core team. This avoids work on something that is already in progress, that does
not fit the project, or that would be better done in another way.

- **Bug**: describe what you did, what you expected and what you got. Include the versions of larixite and Python, the
  full error message and, if you can share it, the structure file (CIF or XYZ) that gives the problem.
- **Feature**: describe the scientific problem you want to solve and the workflow you have in mind, before the
  implementation.

Start working on the code once the solution is agreed in the issue.

## Then work on a separate branch

1. Fork the repository and clone your fork.
2. Create a branch from an up-to-date `main`, with a name that describes the change:

   ```bash
   git remote add upstream https://github.com/xraypy/larixite.git
   git fetch upstream
   git switch -c fix-cif-occupancy upstream/main
   ```

3. Install larixite with the development tools. With [pixi](https://pixi.sh), the `dev` environment contains everything.
   If you do not have pixi, install it with `curl -fsSL https://pixi.sh/install.sh | bash` (Linux, macOS) or
   `winget install prefix-dev.pixi` (Windows), then open a new terminal.

   ```bash
   pixi shell -e dev
   pre-commit install
   ```

   Without pixi, in your own Python environment (Python >= 3.11): `pip install -e ".[dev,web]"`.

4. Make your changes, with their tests.

**Keep one branch for each feature or bug fix.** Small and focused changes are easier to review and are merged sooner.
If you find another problem on the way, open another issue.

## Test on real data

**Prefer real data and real workflows to synthetic ones**: a published crystal structure, with its partial occupancies
and imperfections, finds problems that an ideal structure made for the test does not show.

- Use the structures in `tests/structs/`, or add a new one if none of them shows the problem. Check that it can be
  redistributed, and give its source in the file name, as for the others (e.g. `ZnO_wurtzite_Weber1923_COD-1011259.cif`).
- Test the workflow as a user would run it: from the structure file to the input for FDMNES or FEFF. If your change
  modifies the inputs, run the calculation when you can and compare the spectra before and after.
- For a bug, add a test that fails without your fix.

Run the tests and the checks before opening the pull request:

```bash
python -m pytest -n auto
pre-commit run --files <the files you changed>
```

With pixi, `pixi run test`, `pixi run lint` and `pixi run typecheck` do the same without activating the environment. If
you change the dependencies in `pyproject.toml`, run `pixi lock` and commit `pixi.lock` too.

`ruff` and `mypy` still report errors in the older code. Do not add new ones, and leave the others out of your changes.

## Code

- Use type hints, and [pydantic](https://docs.pydantic.dev) models for new data structures.
- Follow the style of the code around your changes.
- Describe the changes visible to the users in [CHANGELOG.md](CHANGELOG.md), under the version not released yet.

[AGENTS.md](AGENTS.md) gives a short overview of the code. It is written for AI agents, but it is useful to humans too.

## Open a pull request

Push the branch to your fork and open a pull request (merge request) to `main`:

- link the issue where the change was discussed (e.g. `Fixes #12`);
- explain what the change does and how you tested it, on which data;
- fill in the AI disclosure, also if you did not use any AI tool.

The tests run automatically on all the supported Python versions. A member of the core team will review the pull request
and may ask for changes: push them to the same branch.

## Use of AI tools

AI tools are allowed under the conditions of the [AI policy](AI_POLICY.md). In short: you are responsible for the code
you submit and must be able to explain it, you must disclose the use of AI, and you must write to the developers
yourself.

If you work with an AI agent, we propose to follow the [workflow described in AGENTS.md](AGENTS.md#workflow-with-the-developer):
you approve the design and the roadmap before any code is written, then you check and test each step before it is
committed. Before the pull request, have the code reviewed at least in a fresh session of the agent, better by a different
model or another developer. If you work in another way, describe your workflow in detail in the AI disclosure of the pull request.

## License

larixite is released under the [MIT license](LICENSE), and your contributions will be released under the same license.
