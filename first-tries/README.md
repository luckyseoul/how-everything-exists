# Do brand-new states follow the rules from the first try?

**No clear drop in the first archived rows.** Across 200 circuits, the first ten rows score 0.98 ± 0.12 relative to later rows. Of 49,900 later blocks, 42.9% score at or below them. The first row alone scores 1.20 ± 0.38.

## Why we looked

Nick's idea is that the rules are a response: they came with the parting and weren't there before it. [Lee Smolin](https://arxiv.org/abs/1205.3707) has a sharper version. He says the first few tries of a state that has never existed aren't covered by any law, and that a law takes hold once enough of them have piled up. He also says how to test it: make a state that is new to the universe and watch.

Quantum computers make new states all the time. In 2019 Google ran about a thousand random circuits on up to 53 qubits, tried each one hundreds of thousands of times, and [published every try](https://zenodo.org/records/4458289).

## How it works

Each line of the data is one try: the bits that came out, and the odds the quantum rules gave them. Take those odds, multiply by the number of possible answers and subtract 1. For these random circuits the average is near 1 for ideal sampling, zero in expectation for uniform bits, and between 0.08 and 0.41 for this one, because it's noisy.

`first.py` compares the first tries with the rest of the same run, over 200 circuits of 12 to 30 qubits with 500,000 tries each. The comparison was fixed before we looked at any first tries. The error bars come from the spread among thousands of later blocks of the same length, so they describe later variations under the device conditions. Dividing the score by that spread does not give a calibrated significance against uniformly random bits.

| Tries | Match, compared with the rest of the run |
| --- | --- |
| The first 1 | 1.20 ± 0.38 |
| The first 3 | 0.97 ± 0.22 |
| The first 10 | 0.98 ± 0.12 |
| The first 100 | 1.006 ± 0.038 |
| The first 1,000 | 1.005 ± 0.013 |

The rest is in [first.txt](first.txt). A separate check found evidence against complete shuffling in the measurement files. In 50 of the 60 we checked with `order.c`, some bits drift between the first half and the second by far more than a shuffled file would allow.

## What it can't say

- **It doesn't rule out Smolin's idea.** His proposal does not specify a distribution for the first ten scores. He doesn't say how many tries a law needs, or what the early ones look like. He also allows for parts that do have a past, and these states were built from gates that had been run many times before.
- **The first try on record may not be the first ever.** Google could have run some of these circuits in practice, and we found nothing in the paper that says either way. A law that settles in within a handful of tries could hide there.
- **It says nothing about the start of the universe.** Shuffling within either half would leave the drift check unchanged. The score uses amplitude files, so drift in a measurement file also cannot establish their exact row order.
- It's one machine, and nobody else has checked this.

A search of arXiv on December 23, 2026, found no earlier test.

## Run it

~~~sh
./run.sh        # 2.2 GB download, then a couple of minutes on two cores
~~~

The data belongs to Google's team ([Arute and co-authors, 2019](https://www.nature.com/articles/s41586-019-1666-5)). Gil Kalai, Yosef Rinott and Tomer Shoham [went through it first](https://arxiv.org/abs/2305.01064). They found no significant difference in how well the first and second halves of a run match the rules.
