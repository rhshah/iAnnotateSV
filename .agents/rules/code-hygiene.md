# Code hygiene

## Rules (each with its reason)

1. **No duplicated logic.** Before writing a block, look for a helper that already does it. A second copy of a logic
   block becomes one function in the module that owns the concept (`helper.py` if it is shared). Reason (owner,
   2026-12-20): two copies drift apart, and a fix lands in only one.
2. **No unused code**: imports, variables, functions, parameters, files. Delete code rather than commenting it out;
   git keeps it. Reason (owner, 2026-12-20): dead code misleads readers and hides what is live.
3. **Logging.** Reason for the whole group: importing the package must leave the caller's logging alone (D11,
   importable package; owner, 2026-12-20).
   - Each module uses `logger = logging.getLogger(__name__)`.
   - `logging.basicConfig` and `coloredlogs.install` run only in the entry points `iAnnotateSV.main` and
     `AddExternalAnnotations.main`, never at import.
   - Use `logger.warning`, never `warn`; no `print` in package code.
   - A message names what it acted on (file, SV as `chr1:pos1>chr2:pos2`, gene) and what happened.
   - A message changes in the same commit as the behaviour it describes.
   - Never log identifiers or the OncoKB token (`security.md`).
4. **Comments and docstrings say why, or state the contract**; they do not restate the next line. They change in the
   same commit as the code they describe. A comment that contradicts the code is a bug. A TODO carries a defect ID
   or a plan task. Reason (owner, 2026-12-20): a stale comment is worse than none.
5. **Scope.** New and changed code meets these rules, and a function you change is brought up to them. Do not
   reformat untouched code in an unrelated commit. Reason (owner, 2026-12-20):
   unrelated reformatting buries the real change in review and in the golden evidence.
6. **The import path is set by whoever starts Python**, never by a file: pytest's `pythonpath`, or a child process's
   environment. The files that `per-file-ignores` lists for `TID251` are the exceptions. Reason (owner, 2026-12-31): a
   path edit in one module changes every module imported after it, and each copy needs a silenced import warning
   (DEC-049).

## ruff

`[tool.ruff.lint]` in `pyproject.toml`, run as `ruff check .` in the hook and in CI: `E9` syntax errors; `F63` invalid
comparisons; `F7` syntax errors in statements; `F82` undefined names; `F401` unused import; `F811` redefinition of
unused name; `F841` unused local variable; `B007` unused loop variable; `ERA001` commented-out code; `T201` `print`;
`TID251` any use of `sys.path` or `site.addsitedir`, reads included (rule 6; the files `per-file-ignores` lists are the
exceptions); and checks that cannot fail (`testing.md` rule 1): `B015` a comparison whose result is unused (a missing
`assert`); `B017` `pytest.raises(Exception)`; `PLR0124` a name compared with itself (not a call such as `f() == f()`);
`PLR0133` two constants compared; `PLW0129` an assert on a string literal; `PT011` `pytest.raises` of a broad exception
(`ValueError`, `OSError` and its aliases, `Exception`, `BaseException`) with no `match`, though not `SystemExit`;
`PT017` an assert on the caught exception inside `except`, which never runs when nothing is raised.
