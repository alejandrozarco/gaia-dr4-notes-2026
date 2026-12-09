import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dl
t = dl.get('https://ps1images.stsci.edu/cgi-bin/ps1filenames.py', 'q/ps1_filenames.txt',
           params={'ra': 201.3077, 'dec': 54.9970, 'filters': 'grizy', 'type': 'stack,warp'}, text=True)
L = t.splitlines(); print(len(L)); print('\n'.join(L[:6]))
