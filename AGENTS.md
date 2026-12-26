# House rules

For anyone, or any AI, working in this repo. Read [HANDOFF.md](HANDOFF.md) first, then [gaps.md](gaps.md), then [framework.md](framework.md).

## The goal

One cohesive, speculative account of how everything came to exist. Keep as much as science can currently back up. Speculate only where there is a hole, and only as far as logic allows. Fewer guesses is progress. More pieces is not.

## Rules for the content

- **Label every step.** Measured: seen directly or made in a lab. Supported: fits the evidence but not seen directly. Speculative: a best guess, or unknown.
- **A new unseen part has to pay its way.** It must remove at least one existing guess.
- **Go at the source.** When a question is about what started something, reason it through before reaching for more studies.
- **Don't reopen dropped ideas** without new evidence. They are listed in [log.md](log.md) with reasons: the lock, the backward-time twin, the balance before the start, the cycle, and black holes feeding dark energy.
- **Say what cuts against it.** [papers.md](papers.md) and [gaps.md](gaps.md) both have a place for that. A result that hurts the framework goes in the same day.
- **Credit the source.** Most results here belong to other people. Say so, and link them.
- **Record new ideas in [log.md](log.md)** with who, when and what happened to them.

## Rules for the words

- Plain words and short sentences. Explain a technical term the first time, or leave it out.
- The terms this uses: nothing and everything, separation, letting go, stuck, push and pull, the receipt, witness, the bubble, the burst, the jolt, the oldest light.
- Never leave a placeholder in a file. If a value or a path isn't known, say what is missing.

## Rules for the numbers

- Every number in `framework.md` has a link beside it, a line in `check.py`, or a place in the list of standard results under Sources.
- Read at least the abstract before citing a paper, and check that it says what the sentence says.
- Run `python3 check.py` before every commit. If the words around a number change, change them in `check.py` too.
- After changing the fits, run `python3 figures/draw.py`.

## Housekeeping

- Commit straight to `main`. No branches.
- Nick authorized public visibility for this repository on December 25, 2026. Get his permission before posting material elsewhere or publishing separate documents.
- The live document is separate from this repo. When `framework.md` or `papers.md` changes, change the live document to match, and the other way round. If you can't edit one of them, say so in the handoff.
- Papers under copyright don't go in the repo. Link them.
- End a session with a new entry at the top of [HANDOFF.md](HANDOFF.md).
