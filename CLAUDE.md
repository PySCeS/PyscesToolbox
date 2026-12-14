# General instructions for Claude Code

- These instructions are on top of the global settings specified in `.claude/settings.local.json`
- The project is installed in an editable install in `~/src/git/PyscesToolbox` with a virtual environment in `~/.virtualenvs/pydev314`. The virtual environment also has an editable install for pysces (dependency of this project) at `~/src/git/pysces`.
- I am using uv rather than pip to save disk space due to uv's use of reflinks. Create virtual environments with `uv venv` and install packages with `uv pip`. `pip` is aliased to `uv pip` in my shell.
- Avoid source-activating environments during your work. Rather call the executable directly (`~/.virtualenvs/pydev314/bin/python ...`).
- By default you are working in a Bash sandbox with write access to specific folders as specified in `.claude/settings.local.json`.
- My shell is zsh.
- The premise is that local writes are okay, but remote writes are not. My default mode is accept-edits. Changing the remote codebase (push, workflow triggers, GH write, etc.) is not allowed.
- Work one step at a time. Prompt me to review code changes before committing them. Don't automatically commit changes.
- Work on a feature branch, never directly on `development` or `main`.
- Do one numbered subpoint at a time. Wait for the user's "continue" before moving to the next.
- After each subpoint, give a summary, which files are changed and why, and flag anything that needs a closer look.
- One commit per subpoint.
- Plan approval does not mean go. Only do the specific tasks I ask for. I will specifically instruct you to start plan implementation.
- Access to github is via a fine-grained read-only access token that can access Github Actions in `PySCeS/PyscesToolbox` and `PySCeS/pysces`.
- Format newly generated code with ruff using a line-length of 90, double-quotes for docstrings and single-quotes for strings and inline quotes. See `ruff.toml` in this repo.