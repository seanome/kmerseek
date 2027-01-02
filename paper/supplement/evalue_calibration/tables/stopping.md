# Stopping tests and search results

[Study design and rules](../stopping.md)

The added counts simulate a rise in the last three usable bins. Exact means the rule excluded all three and no others. Missed means the fit kept all three. The search tables compare distinct pairs found with the expected number. Closer and farther compare the absolute distance from 1 with the current rule. Ties count in neither column. Each row counts searches for the indicated subset, including unchanged results when another method changed the fit.

### All random databases

Of 691 attempts, 510 produced a fit and 480 could test for a stop.

| Rule | Early stops | Lost ≥4 bins | Lost ≥8 bins |
|---|---:|---:|---:|
| current | 30 | 17 | 13 |
| direct | 17 | 7 | 3 |
| confirmed | 0 | 0 | 0 |
| pooled | 2 | 1 | 0 |
| later | 1 | 0 | 0 |
| targeted | 17 | 4 | 0 |

| Added counts | Rule | Tests | ≥2 bins early | 1 early | Exact | 1 late | 2 late | Missed |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1.5× | current | 456 | 15 | 2 | 335 | 47 | 14 | 43 |
| 1.5× | direct | 456 | 6 | 1 | 340 | 53 | 15 | 41 |
| 1.5× | confirmed | 456 | 0 | 1 | 190 | 23 | 0 | 242 |
| 1.5× | pooled | 456 | 0 | 74 | 303 | 23 | 0 | 56 |
| 1.5× | later | 456 | 0 | 4 | 320 | 49 | 10 | 73 |
| 1.5× | targeted | 456 | 2 | 4 | 342 | 49 | 14 | 45 |
| 2× | current | 456 | 15 | 2 | 432 | 3 | 0 | 4 |
| 2× | direct | 456 | 6 | 1 | 447 | 2 | 0 | 0 |
| 2× | confirmed | 456 | 0 | 1 | 432 | 2 | 0 | 21 |
| 2× | pooled | 456 | 0 | 189 | 267 | 0 | 0 | 0 |
| 2× | later | 456 | 0 | 5 | 444 | 3 | 0 | 4 |
| 2× | targeted | 456 | 2 | 5 | 442 | 3 | 0 | 4 |

### Fresh random databases 21 to 30

Of 230 attempts, 170 produced a fit and 160 could test for a stop.

| Rule | Early stops | Lost ≥4 bins | Lost ≥8 bins |
|---|---:|---:|---:|
| current | 10 | 3 | 3 |
| direct | 5 | 1 | 0 |
| confirmed | 0 | 0 | 0 |
| pooled | 1 | 0 | 0 |
| later | 1 | 0 | 0 |
| targeted | 7 | 0 | 0 |

| Added counts | Rule | Tests | ≥2 bins early | 1 early | Exact | 1 late | 2 late | Missed |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1.5× | current | 154 | 3 | 0 | 119 | 12 | 4 | 16 |
| 1.5× | direct | 154 | 1 | 0 | 124 | 11 | 5 | 13 |
| 1.5× | confirmed | 154 | 0 | 0 | 65 | 1 | 0 | 88 |
| 1.5× | pooled | 154 | 0 | 27 | 102 | 6 | 0 | 19 |
| 1.5× | later | 154 | 0 | 1 | 112 | 13 | 4 | 24 |
| 1.5× | targeted | 154 | 0 | 1 | 120 | 13 | 4 | 16 |
| 2× | current | 154 | 3 | 0 | 149 | 1 | 0 | 1 |
| 2× | direct | 154 | 1 | 0 | 153 | 0 | 0 | 0 |
| 2× | confirmed | 154 | 0 | 0 | 145 | 0 | 0 | 9 |
| 2× | pooled | 154 | 0 | 68 | 86 | 0 | 0 | 0 |
| 2× | later | 154 | 0 | 1 | 151 | 1 | 0 | 1 |
| 2× | targeted | 154 | 0 | 1 | 151 | 1 | 0 | 1 |

### Rises that cover eight or ten bins

All random databases. A correct stop here drops at least eight bins, so the safeguard can act on it. Each test needs eight usable bins before the rise and no gaps within it. Late means the fit kept some raised bins. Missed means it kept all of them.

| Raised bins | Added | Rule | Tests | Early | Exact | Late | Missed |
|---:|---:|---|---:|---:|---:|---:|---:|
| 8 | 10% | current | 390 | 11 | 79 | 97 | 203 |
| 8 | 10% | targeted | 390 | 0 | 45 | 102 | 243 |
| 8 | 20% | current | 390 | 11 | 293 | 48 | 38 |
| 8 | 20% | targeted | 390 | 4 | 287 | 59 | 40 |
| 8 | 50% | current | 390 | 11 | 371 | 2 | 6 |
| 8 | 50% | targeted | 390 | 7 | 375 | 2 | 6 |
| 8 | 100% | current | 390 | 11 | 378 | 0 | 1 |
| 8 | 100% | targeted | 390 | 8 | 381 | 0 | 1 |
| 10 | 10% | current | 330 | 8 | 116 | 101 | 105 |
| 10 | 10% | targeted | 330 | 0 | 66 | 97 | 167 |
| 10 | 20% | current | 330 | 8 | 293 | 14 | 15 |
| 10 | 20% | targeted | 330 | 3 | 296 | 16 | 15 |
| 10 | 50% | current | 330 | 8 | 316 | 1 | 5 |
| 10 | 50% | targeted | 330 | 7 | 317 | 1 | 5 |
| 10 | 100% | current | 330 | 8 | 322 | 0 | 0 |
| 10 | 100% | targeted | 330 | 7 | 323 | 0 | 0 |

### All random searches changed by the eight-bin safeguard

| Cutoff | Rule | Tests | Closer to 1 | Farther from 1 | Within 0.8–1.25 | Above 1.25 | Median absolute distance from 1 |
|---:|---|---:|---:|---:|---:|---:|---:|
| 100 | current | 13 | 0 | 0 | 4 | 0 | 0.635 |
| 100 | pooled | 13 | 10 | 3 | 12 | 0 | 0.092 |
| 100 | later | 13 | 10 | 3 | 12 | 0 | 0.092 |
| 100 | targeted | 13 | 10 | 3 | 12 | 0 | 0.092 |
| 10 | current | 13 | 0 | 0 | 3 | 0 | 0.773 |
| 10 | pooled | 13 | 12 | 1 | 12 | 0 | 0.108 |
| 10 | later | 13 | 12 | 1 | 12 | 0 | 0.108 |
| 10 | targeted | 13 | 12 | 1 | 12 | 0 | 0.108 |
| 1 | current | 13 | 0 | 0 | 2 | 1 | 0.862 |
| 1 | pooled | 13 | 12 | 1 | 8 | 0 | 0.147 |
| 1 | later | 13 | 12 | 1 | 8 | 0 | 0.147 |
| 1 | targeted | 13 | 12 | 1 | 8 | 0 | 0.147 |
| 0.1 | current | 13 | 0 | 0 | 1 | 1 | 0.927 |
| 0.1 | pooled | 13 | 12 | 1 | 6 | 0 | 0.220 |
| 0.1 | later | 13 | 12 | 1 | 6 | 0 | 0.220 |
| 0.1 | targeted | 13 | 12 | 1 | 6 | 0 | 0.220 |

### First 20 random databases

Of 461 attempts, 340 produced a fit and 320 could test for a stop.

| Rule | Early stops | Lost ≥4 bins | Lost ≥8 bins |
|---|---:|---:|---:|
| current | 20 | 14 | 10 |
| direct | 12 | 6 | 3 |
| confirmed | 0 | 0 | 0 |
| pooled | 1 | 1 | 0 |
| later | 0 | 0 | 0 |
| targeted | 10 | 4 | 0 |

| Added counts | Rule | Tests | ≥2 bins early | 1 early | Exact | 1 late | 2 late | Missed |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1.5× | current | 302 | 12 | 2 | 216 | 35 | 10 | 27 |
| 1.5× | direct | 302 | 5 | 1 | 216 | 42 | 10 | 28 |
| 1.5× | confirmed | 302 | 0 | 1 | 125 | 22 | 0 | 154 |
| 1.5× | pooled | 302 | 0 | 47 | 201 | 17 | 0 | 37 |
| 1.5× | later | 302 | 0 | 3 | 208 | 36 | 6 | 49 |
| 1.5× | targeted | 302 | 2 | 3 | 222 | 36 | 10 | 29 |
| 2× | current | 302 | 12 | 2 | 283 | 2 | 0 | 3 |
| 2× | direct | 302 | 5 | 1 | 294 | 2 | 0 | 0 |
| 2× | confirmed | 302 | 0 | 1 | 287 | 2 | 0 | 12 |
| 2× | pooled | 302 | 0 | 121 | 181 | 0 | 0 | 0 |
| 2× | later | 302 | 0 | 4 | 293 | 2 | 0 | 3 |
| 2× | targeted | 302 | 2 | 4 | 291 | 2 | 0 | 3 |

### Random databases 11 to 20

Of 230 attempts, 170 produced a fit and 160 could test for a stop.

| Rule | Early stops | Lost ≥4 bins | Lost ≥8 bins |
|---|---:|---:|---:|
| current | 9 | 5 | 2 |
| direct | 5 | 2 | 0 |
| confirmed | 0 | 0 | 0 |
| pooled | 1 | 1 | 0 |
| later | 0 | 0 | 0 |
| targeted | 7 | 3 | 0 |

| Added counts | Rule | Tests | ≥2 bins early | 1 early | Exact | 1 late | 2 late | Missed |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1.5× | current | 151 | 4 | 1 | 107 | 21 | 5 | 13 |
| 1.5× | direct | 151 | 2 | 0 | 104 | 24 | 5 | 16 |
| 1.5× | confirmed | 151 | 0 | 0 | 61 | 15 | 0 | 75 |
| 1.5× | pooled | 151 | 0 | 22 | 100 | 11 | 0 | 18 |
| 1.5× | later | 151 | 0 | 1 | 102 | 21 | 4 | 23 |
| 1.5× | targeted | 151 | 2 | 1 | 108 | 21 | 5 | 14 |
| 2× | current | 151 | 4 | 1 | 143 | 1 | 0 | 2 |
| 2× | direct | 151 | 2 | 0 | 148 | 1 | 0 | 0 |
| 2× | confirmed | 151 | 0 | 0 | 146 | 1 | 0 | 4 |
| 2× | pooled | 151 | 0 | 55 | 96 | 0 | 0 | 0 |
| 2× | later | 151 | 0 | 1 | 147 | 1 | 0 | 2 |
| 2× | targeted | 151 | 2 | 1 | 145 | 1 | 0 | 2 |

### Fresh searches changed by the eight-bin safeguard

| Cutoff | Rule | Tests | Closer to 1 | Farther from 1 | Within 0.8–1.25 | Above 1.25 | Median absolute distance from 1 |
|---:|---|---:|---:|---:|---:|---:|---:|
| 100 | current | 3 | 0 | 0 | 1 | 0 | 0.630 |
| 100 | pooled | 3 | 2 | 1 | 2 | 0 | 0.102 |
| 100 | later | 3 | 2 | 1 | 2 | 0 | 0.102 |
| 100 | targeted | 3 | 2 | 1 | 2 | 0 | 0.102 |
| 10 | current | 3 | 0 | 0 | 1 | 0 | 0.772 |
| 10 | pooled | 3 | 3 | 0 | 3 | 0 | 0.103 |
| 10 | later | 3 | 3 | 0 | 3 | 0 | 0.103 |
| 10 | targeted | 3 | 3 | 0 | 3 | 0 | 0.103 |
| 1 | current | 3 | 0 | 0 | 1 | 0 | 0.862 |
| 1 | pooled | 3 | 2 | 1 | 2 | 0 | 0.185 |
| 1 | later | 3 | 2 | 1 | 2 | 0 | 0.185 |
| 1 | targeted | 3 | 2 | 1 | 2 | 0 | 0.185 |
| 0.1 | current | 3 | 0 | 0 | 0 | 0 | 0.873 |
| 0.1 | pooled | 3 | 2 | 1 | 1 | 0 | 0.220 |
| 0.1 | later | 3 | 2 | 1 | 1 | 0 | 0.220 |
| 0.1 | targeted | 3 | 2 | 1 | 1 | 0 | 0.220 |

### First 20 databases where the later rule changed the fit

| Cutoff | Rule | Tests | Closer to 1 | Farther from 1 | Within 0.8–1.25 | Above 1.25 | Median absolute distance from 1 |
|---:|---|---:|---:|---:|---:|---:|---:|
| 100 | current | 20 | 0 | 0 | 10 | 0 | 0.189 |
| 100 | pooled | 20 | 18 | 2 | 18 | 0 | 0.085 |
| 100 | later | 20 | 18 | 2 | 18 | 0 | 0.085 |
| 100 | targeted | 20 | 8 | 2 | 17 | 0 | 0.123 |
| 10 | current | 20 | 0 | 0 | 12 | 0 | 0.128 |
| 10 | pooled | 20 | 12 | 8 | 19 | 0 | 0.108 |
| 10 | later | 20 | 12 | 8 | 19 | 0 | 0.108 |
| 10 | targeted | 20 | 9 | 1 | 19 | 0 | 0.107 |
| 1 | current | 20 | 0 | 0 | 11 | 1 | 0.151 |
| 1 | pooled | 20 | 11 | 9 | 11 | 0 | 0.165 |
| 1 | later | 20 | 11 | 9 | 11 | 0 | 0.165 |
| 1 | targeted | 20 | 10 | 0 | 16 | 0 | 0.107 |
| 0.1 | current | 20 | 0 | 0 | 7 | 2 | 0.292 |
| 0.1 | pooled | 20 | 12 | 8 | 9 | 0 | 0.236 |
| 0.1 | later | 20 | 12 | 8 | 9 | 0 | 0.236 |
| 0.1 | targeted | 20 | 10 | 0 | 11 | 1 | 0.109 |

### First 20 databases with at least eight bins discarded

| Cutoff | Rule | Tests | Closer to 1 | Farther from 1 | Within 0.8–1.25 | Above 1.25 | Median absolute distance from 1 |
|---:|---|---:|---:|---:|---:|---:|---:|
| 100 | current | 10 | 0 | 0 | 3 | 0 | 0.816 |
| 100 | pooled | 10 | 8 | 2 | 10 | 0 | 0.091 |
| 100 | later | 10 | 8 | 2 | 10 | 0 | 0.091 |
| 100 | targeted | 10 | 8 | 2 | 10 | 0 | 0.091 |
| 10 | current | 10 | 0 | 0 | 2 | 0 | 0.886 |
| 10 | pooled | 10 | 9 | 1 | 9 | 0 | 0.109 |
| 10 | later | 10 | 9 | 1 | 9 | 0 | 0.109 |
| 10 | targeted | 10 | 9 | 1 | 9 | 0 | 0.109 |
| 1 | current | 10 | 0 | 0 | 1 | 1 | 0.924 |
| 1 | pooled | 10 | 10 | 0 | 6 | 0 | 0.133 |
| 1 | later | 10 | 10 | 0 | 6 | 0 | 0.133 |
| 1 | targeted | 10 | 10 | 0 | 6 | 0 | 0.133 |
| 0.1 | current | 10 | 0 | 0 | 1 | 1 | 0.964 |
| 0.1 | pooled | 10 | 10 | 0 | 5 | 0 | 0.156 |
| 0.1 | later | 10 | 10 | 0 | 5 | 0 | 0.156 |
| 0.1 | targeted | 10 | 10 | 0 | 5 | 0 | 0.156 |

### First 20 databases with fewer than eight bins discarded

| Cutoff | Rule | Tests | Closer to 1 | Farther from 1 | Within 0.8–1.25 | Above 1.25 | Median absolute distance from 1 |
|---:|---|---:|---:|---:|---:|---:|---:|
| 100 | current | 10 | 0 | 0 | 7 | 0 | 0.154 |
| 100 | pooled | 10 | 10 | 0 | 8 | 0 | 0.078 |
| 100 | later | 10 | 10 | 0 | 8 | 0 | 0.078 |
| 100 | targeted | 10 | 0 | 0 | 7 | 0 | 0.154 |
| 10 | current | 10 | 0 | 0 | 10 | 0 | 0.082 |
| 10 | pooled | 10 | 3 | 7 | 10 | 0 | 0.106 |
| 10 | later | 10 | 3 | 7 | 10 | 0 | 0.106 |
| 10 | targeted | 10 | 0 | 0 | 10 | 0 | 0.082 |
| 1 | current | 10 | 0 | 0 | 10 | 0 | 0.083 |
| 1 | pooled | 10 | 1 | 9 | 5 | 0 | 0.197 |
| 1 | later | 10 | 1 | 9 | 5 | 0 | 0.197 |
| 1 | targeted | 10 | 0 | 0 | 10 | 0 | 0.083 |
| 0.1 | current | 10 | 0 | 0 | 6 | 1 | 0.109 |
| 0.1 | pooled | 10 | 2 | 8 | 4 | 0 | 0.328 |
| 0.1 | later | 10 | 2 | 8 | 4 | 0 | 0.328 |
| 0.1 | targeted | 10 | 0 | 0 | 6 | 1 | 0.109 |

### Changed fits on random databases 11 to 20

| Cutoff | Rule | Tests | Closer to 1 | Farther from 1 | Within 0.8–1.25 | Above 1.25 | Median absolute distance from 1 |
|---:|---|---:|---:|---:|---:|---:|---:|
| 100 | current | 9 | 0 | 0 | 6 | 0 | 0.155 |
| 100 | pooled | 9 | 9 | 0 | 9 | 0 | 0.081 |
| 100 | later | 9 | 9 | 0 | 9 | 0 | 0.081 |
| 100 | targeted | 9 | 2 | 0 | 8 | 0 | 0.153 |
| 10 | current | 9 | 0 | 0 | 7 | 0 | 0.088 |
| 10 | pooled | 9 | 4 | 5 | 8 | 0 | 0.104 |
| 10 | later | 9 | 4 | 5 | 8 | 0 | 0.104 |
| 10 | targeted | 9 | 2 | 0 | 8 | 0 | 0.075 |
| 1 | current | 9 | 0 | 0 | 7 | 0 | 0.098 |
| 1 | pooled | 9 | 2 | 7 | 5 | 0 | 0.178 |
| 1 | later | 9 | 2 | 7 | 5 | 0 | 0.178 |
| 1 | targeted | 9 | 2 | 0 | 8 | 0 | 0.069 |
| 0.1 | current | 9 | 0 | 0 | 5 | 0 | 0.111 |
| 0.1 | pooled | 9 | 3 | 6 | 4 | 0 | 0.274 |
| 0.1 | later | 9 | 3 | 6 | 4 | 0 | 0.274 |
| 0.1 | targeted | 9 | 2 | 0 | 6 | 0 | 0.107 |

### Shuffled yeast searches where either alternative changed the fit

| Cutoff | Rule | Tests | Closer to 1 | Farther from 1 | Within 0.8–1.25 | Above 1.25 | Median absolute distance from 1 |
|---:|---|---:|---:|---:|---:|---:|---:|
| 100 | current | 15 | 0 | 0 | 5 | 0 | 0.239 |
| 100 | pooled | 15 | 3 | 12 | 2 | 0 | 0.345 |
| 100 | later | 15 | 2 | 0 | 6 | 0 | 0.214 |
| 100 | targeted | 15 | 2 | 0 | 6 | 0 | 0.214 |
| 10 | current | 15 | 0 | 0 | 2 | 0 | 0.313 |
| 10 | pooled | 15 | 6 | 9 | 3 | 1 | 0.450 |
| 10 | later | 15 | 2 | 0 | 2 | 0 | 0.290 |
| 10 | targeted | 15 | 2 | 0 | 2 | 0 | 0.290 |
| 1 | current | 15 | 0 | 0 | 1 | 0 | 0.419 |
| 1 | pooled | 15 | 7 | 8 | 1 | 2 | 0.447 |
| 1 | later | 15 | 2 | 0 | 1 | 0 | 0.419 |
| 1 | targeted | 15 | 2 | 0 | 1 | 0 | 0.419 |
| 0.1 | current | 15 | 0 | 0 | 1 | 0 | 0.539 |
| 0.1 | pooled | 15 | 6 | 8 | 1 | 2 | 0.592 |
| 0.1 | later | 15 | 2 | 0 | 1 | 0 | 0.526 |
| 0.1 | targeted | 15 | 2 | 0 | 1 | 0 | 0.526 |
