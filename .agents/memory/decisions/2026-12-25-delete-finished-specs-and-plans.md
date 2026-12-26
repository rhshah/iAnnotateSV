# Finished specs and plans are deleted; the findings spec stays

- **Date:** 2026-12-25 (owner)
- **Decision:** a spec or plan under `docs/superpowers/` is deleted in the pull request that finishes its work. The
  findings spec (`2026-12-03-sv-annotation-findings-and-strategy.md`) is kept, because about 27 files cite its
  sections: its defect register, output rule and open questions are still in use. The rule and the steps before a
  deletion are in `.agents/rules/docs.md`, "Specs and plans".
- **First use:** the plans for phase 0 (1.3.1), the breakpoint fixes (1.4.0) and the sv_annotator merge (1.6.0) were
  deleted on 2026-12-25. Not deleted then, because their work is not finished: the docs-site spec and plan (open
  follow-ups), the Genome Nexus port plan (parked), the roadmap, the reference-sets spec and the 1.7.0 spec.
- **Reason (owner, 2026-12-25):** after asking why specs are committed to the public repo: "when we finish one specs
  implementation we should also delete it if we are keeping in the repo", then "Keep findings spec, delete the rest
  when done".
- **Not taken:** moving specs and plans out of the public repo (agents and contributors would lose the files the rules
  cite); trimming them; deleting the findings spec after moving its parts elsewhere.
- **Known limit:** deleting keeps the tree tidy but does not unpublish. Git history keeps every deleted file.
