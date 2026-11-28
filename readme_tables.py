"""Print the 'Published vs generated values' table of README.md from compare.csv (run after replay.py)."""
import csv

rows = list(csv.DictReader(open("compare.csv")))
sel = lambda p, d, i: next(r for r in rows if r["panel"] == p and r["day"] == str(d) and r["dot"] == str(i))
print('<table>')
print('<tr><th rowspan="2">Figure 10 panel</th><th rowspan="2">day</th><th rowspan="2">dot</th><th rowspan="2">stream position</th>'
      '<th colspan="3">Coefficient Sparsity</th></tr>')
print('<tr><th>published</th><th>generated</th><th>diff</th></tr>')
for p in "cd":
    for d in (1, 4, 8):
        for i in (1, 30):
            r = sel(p, d, i)
            print(f'<tr><td>{p}</td><td>{d}</td><td>{i}</td><td>{r["stream_position"]}</td><td>{float(r["published"]):.6f}</td>'
                  f'<td>{float(r["generated"]):.6f}</td><td>{r["diff"]}</td></tr>')
print('</table>')
