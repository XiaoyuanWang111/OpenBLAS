import sys
def read(files):
    d = {}
    for f in files:
        for l in open(f):
            p = l.split()
            if len(p) == 4: d[tuple(p[:3])] = min(d.get(tuple(p[:3]), 1e99), float(p[3]))
    return d
k = sys.argv.index('--'); a = read(sys.argv[1:k]); b = read(sys.argv[k + 1:])
print(f"{'':16s}{'n':>8s} {'':12s}{'old ns':>12s}{'new ns':>12s} old/new")
for key in sorted(a, key=lambda t: (t[0], t[2], int(t[1]))):
    print(f'{key[0]:16s}{key[1]:>8s} {key[2]:12s}{a[key]:12.1f}{b[key]:12.1f} {a[key] / b[key]:6.2f}')
