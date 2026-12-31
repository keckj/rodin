# Distributed under the Boost Software License, Version 1.0.
import sys
import csv
from pathlib import Path
import numpy as np


def read(history, full=True):
    rows = Path(history).read_text().splitlines()
    if not full:
        rows = [rows[0], *rows[-3:]]
    return np.genfromtxt(rows, names=True, delimiter=',', invalid_raise=False)


if __name__ == '__main__':
    for filename in sys.argv[1:]:
        data = read(filename)
        print(filename)
        fields = 't L angle gap pmin tip q massOut eOut dm dp de'.split()
        print(' '.join(fields))
        for t in np.arange(.05,1.001,.05):
            i = np.searchsorted(data['t'],t-1.e-10)
            if i>=len(data):
                break
            print(' '.join(f'{data[k][i]:.5g}' for k in fields))
