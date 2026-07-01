# ADFGVX

A small cryptanalysis project for the historical ADFGVX cipher, written in
plain Python (standard library only). The repository ships an encoded sample,
`adfgvx_permuted.encode`, whose ciphertext uses exactly the six ADFGVX symbols
(`a d f g v x`).

## Cursor Cloud specific instructions

- Runtime: plain **Python 3.12** with the **standard library only**. There are
  no third-party dependencies, no dependency manifest (no `requirements.txt` /
  `pyproject.toml` / `setup.py`), no build step, and no automated test suite in
  the current tree.
- The current committed tree contains only `README.md` and
  `adfgvx_permuted.encode`. The original Python sources (`adfgvx2.py`,
  `adfgvx3.py`, `adfgvx4.py`) were deleted in git history and are not part of
  the working tree; recover them from history if needed (e.g.
  `git show 52c0142:adfgvx4.py`). Those historical scripts also used only the
  standard library.
- Run any script directly with `python3 <script>.py` from the repo root; the
  historical scripts read their input files (e.g. the `.encode` sample) via
  relative paths, so run them from the repository root.
- The update script is intentionally minimal: it installs `requirements.txt`
  only if one is added later. Nothing needs installing today.
