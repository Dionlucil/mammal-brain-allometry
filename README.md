# Is the human brain unusually large for our body size?

## Question and data

As a share of body weight the human brain (2.1%) ranks only 10th among the 56 mammals in this table, behind a ground squirrel and a shrew. That share falls as animals get bigger, so I compare each species with a power law fitted on the others. The data are body and brain weights from the `msleep` table in ggplot2 (83 species, 56 with both weights).

## Method

`log10 E = a + b log10 W`, with E the brain weight and W the body weight. The human is left out of the fit and predicted with a 95% interval for a new species. A second model adds a term for primates. Because related species are alike, whole orders are resampled 4,000 times.

## Results

The slope is 0.754 (95% interval 0.701 to 0.807, or 0.695 to 0.805 when orders are resampled). Ten times the body goes with 5.7 times the brain.

| Human compared with | Expected brain, kg | 95% prediction interval | Actual / expected |
|---|---|---|---|
| 55 other mammals | 0.185 | 0.052 to 0.653 | 7.1 |
| 55 mammals with a primate term | 0.458 | 0.162 to 1.299 | 2.9 |
| 8 other primates only | 0.494 | 0.126 to 1.938 | 2.7 |

![Brain against body weight](figures/allometry.png)

Primate brains are 2.94 times larger than those of the other mammals at the same body weight (95% interval 2.02 to 4.27). Against that line the human is borderline (p = 0.047), and with only the 8 other primates in the fit the interval includes the human.

When each of the 56 species is left out in turn, 54 fall inside their 95% interval. The two outside are the human and the macaque. After a Bonferroni correction for 56 comparisons neither is significant (0.16 for the human), so the p-value of 0.003 against all mammals only holds if the human was the species of interest from the start, as it was here.

## Limits

One pair of numbers per species, with no information on how many animals were weighed. The species come from a sleep dataset and are not a random sample. No whale or dolphin in the table has a brain weight. Resampling orders is a rough stand-in for an evolutionary tree. Relative brain size does not measure intelligence. I looked at the residuals of all 56 species before writing the held-out version.

## Files

- `mammal_brain_allometry.ipynb` notebook with equations and all outputs
- `build.py` builds the notebook, `cards.py` draws the cards, `posts.py` writes the post text
- `data/msleep.csv`
- `human_comparison.csv`, `left_out_species.csv`, `lines.csv`, `figures/`, `cards/`

Run: `python build.py`, then `python -m jupyter nbconvert --to notebook --execute --inplace mammal_brain_allometry.ipynb`.

## Data

`msleep`, distributed with ggplot2: https://github.com/tidyverse/ggplot2/blob/main/data-raw/msleep.csv. Weights from V. M. Savage and G. B. West, "A quantitative, theoretical framework for understanding mammalian sleep", PNAS 104 (3), 1051-1056, 2007.
