"""Shared by the scripts of the note on the eclipsing giants: reading the tables, folding, the trapezoid."""
import os, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', 'data', 'eclipsing_giants')

def table(name): return pd.read_csv(os.path.join(DATA, name), comment='#')
def stars(): return [s for s in table('05_results.csv').star if 'shallow' not in s]
def mad(x): x = np.asarray(x); return 1.4826 * np.median(np.abs(x - np.median(x)))
def fold(t, P, T): return (t - T + P / 2) % P - P / 2          # days from the nearest mid-eclipse
def trapezoid(x, W, g): return np.clip((W / 2 + g / 2 - np.abs(x)) / g, 0, 1)    # W length at half depth, g ingress

def light(name, star):
    """series -> (time, magnitude change (fainter = +), scatter)"""
    d = table(name); d = d[d.star == star]
    return {b: (x.bjd_tdb.values, x.dmag.values, x.sigma.values) for b, x in d.groupby('series', sort=False)}
