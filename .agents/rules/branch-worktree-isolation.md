# Pre-GUI and Post-GUI Branch Worktree Isolation (`Plantmatics`)

I enforce strict filesystem isolation between the pre-GUI production pipeline (`main`) and the post-GUI platform (`v2-dev` alongside any v2 feature branches). Switching between pre-GUI and post-GUI branches inside one shared checkout deletes tracked directories out from under open IDE tabs and risks exposing canonical dissertation runs or databases to branch-specific test suites.

## 1. Mandatory Sibling Worktree Policy

* **Fixed Main Checkout (`/home/brandon/Plantmatics`):** Keep the pre-GUI production branch (`main`) permanently checked out in `/home/brandon/Plantmatics`. Never run `git checkout v2-dev` or switch to any post-GUI branch inside `/home/brandon/Plantmatics`.
* **Dedicated Post-GUI Worktree (`/home/brandon/Plantmatics-v2`):** Perform all post-GUI (`v2-dev`) edits, GUI builds, unit test runs, and git commits inside `/home/brandon/Plantmatics-v2`. If that worktree does not exist yet, create it from `/home/brandon/Plantmatics` with `git worktree add /home/brandon/Plantmatics-v2 v2-dev` before editing any post-GUI file.
* **Cross-Branch Porting Workflow:** Whenever a fix applies to both pre-GUI and post-GUI codebases, edit and test `main` inside `/home/brandon/Plantmatics` and port, test, and commit `v2-dev` inside `/home/brandon/Plantmatics-v2`. Run every test command (`tests/run_audit.py` or `scripts/tests/run_audit.py`) with `cwd` inside the owning worktree so `PROJECT_ROOT` resolves strictly to that worktree.

## 2. Shared Toolchain vs. Isolated Runtime Data

* **Allowed Read-Only Symlinks:** To avoid duplicating gigabytes of environments or weights inside `/home/brandon/Plantmatics-v2`, link only shared toolchains (`.venv`, `.venv_LM3`, `LeafMachine3`, and `models`) and list those symlink paths in `.git/info/exclude` so `git status` stays clean.
* **Strictly Isolated Mutable Directories:** Never symlink `runs/`, `data/`, or `outputs/` across worktrees. Each worktree owns its own `runs/`, `data/`, and `outputs/` directories so unit tests, scratch runs, or purge commands in one branch can never alter canonical dissertation outputs in the other.
