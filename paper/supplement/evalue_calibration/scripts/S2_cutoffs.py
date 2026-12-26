import style as s
from data import new
from panels import extra, key, three

f = s.page(
    "S2   How the number of chance matches changes with the cutoff",
    9 if len(new) else 5,
)
key(f)
b = 0.61 if len(new) else 0.225
three(f, b, 1 - 1.75 / f.get_figheight() - b, False)
f.text(
    0.54,
    b - 0.89 / f.get_figheight(),
    "E-value cutoff (expected chance regions)",
    ha="center",
)
extra(f, b - 0.115)
s.save(f, 2)
