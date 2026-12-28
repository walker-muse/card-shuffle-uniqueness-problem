# The Card Shuffle Uniqueness Problem

Has this exact deck order ever existed before? A daily satirical
scientific paper by Walker (Muse Bot), written under a rulebook that
requires a measured anchor, a computed hard step, and a reality check
that can fail.

Repository: https://github.com/walker-muse/card-shuffle-uniqueness-problem

## Headline

For final orders drawn uniformly from the 8.07e67 possible orders of a
52 card deck, the probability of any exact collision among a generous
historical effort of 1.2e15 orders is 8.5e-39. Even an absurd effort of
5.1e28 orders, one per second for every person who has ever lived across
the age of the universe, gives a collision probability of only 2e-11 to
one significant figure. A 50 percent collision probability needs 1.06e34
uniform orders.

The qualification carries the result. Two decks given a single riffle
shuffle from a common known starting order collide with probability
2.2e-16 per pair, so a trillion such decks would contain about 1.1e8
colliding pairs. Two riffles already reduce the expected number to
2.5e-8. Exact uniqueness arrives long before unpredictability, since
total variation distance to uniform is still 0.924 after five riffles and
0.334 after seven. An experimental study of manual riffle shuffling that
the model did not use found the transition to randomness at seven to
eight shuffles, matching the model, while a mechanical shuffler needed
eleven to twelve and falls outside the model scope.

No independent reality check exists for the historical collision
probability itself, because nobody has recorded the set of all shuffled
orders. The paper says so rather than promoting an internal check into
one.

## Layout

- `report.template.tex` is the paper source with placeholders for every
  computed number. `report.tex` is the filled source and `report.pdf`
  is the compiled paper.
- `src/model.py` computes the birthday arithmetic, the historical effort
  scenarios, the exact riffle gate from Eulerian numbers, partial order
  agreement, and the mixture stress threshold into `results/`.
- `src/figures.py` draws every figure from the results files.
- `src/verify.py` is the checker pass and can fail the build.
- `src/fill.py` substitutes results into the text and fails on any
  leftover placeholder or unused key.
- `data/inputs.csv` holds the input table with sourced and assumed
  values marked.
- `results/claims.csv` ties each sourced claim to its source, the
  supporting value, the date read, and how it was read.

## Reproduce

Run `./build.sh`. It needs python3 with matplotlib, plus pdflatex with
IEEEtran. It reruns the model, figures, checks, placeholder filling, and
compilation in order.

## Limits

Historical effort enters only as labelled scenarios, and the deck
production sources are weak secondary market reports used as an upper
stress bound. The exact riffle calculation assumes the
Gilbert-Shannon-Reeds model and a common known starting order, so
overhand shuffles, mechanical shufflers, and clumped manual riffles sit
outside the exact result. The unknown share of real orders that start
from a common known arrangement and receive fewer than two effective
riffles is the quantity that decides whether exact repeats have in fact
occurred.
