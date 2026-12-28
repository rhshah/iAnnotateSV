# One test per behavior, not per input

- **Date:** 2026-12-28 (owner)
- **Decision:** a behavior gets one input. A second input for a behavior already checked, or a table run again over a
  variant of its inputs, is a duplicate. Each row is proved by a break (a mutation of the code it guards) that it
  alone catches; a row no break needs is deleted, and a behavior no row catches gets one. Where one behavior has two
  code paths and so needs two inputs, the code is made one path. Pull requests that add or change rows list
  behavior, input and break. The rule is `.agents/rules/testing.md`, rule 1; it sharpens "a new case is a row in a
  table" (`2026-12-20-test-rules-and-budget.md`), which said where a case goes but not when a case is new.
- **First use:** the D13 fix (PR #88, 1.6.2). Its first test ran every malformed repeat file with and without a header
  line and the CRLF file both ways; the reworked test has one input for each of five behaviors. Simplifying the
  reader to one decode-error path let one input cover that behavior. Dropping the shared header line showed why every
  row is proved by a break: it silently left the min and max width tracking untested until a mutation run caught it.
- **Reason (owner, 2026-12-28):** "as we move forward make sure to optimize testing so it does not get too many test
  and all test are there for a reason", then "One test per behavior, not per input".
- **Not taken:** a mutation-testing tool in CI. The breaks are chosen by hand for the code a change touches; a tool
  would add a dependency and minutes to every run for a suite this size.
