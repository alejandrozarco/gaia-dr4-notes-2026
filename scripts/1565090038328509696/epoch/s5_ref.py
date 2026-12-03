import sys; sys.path.insert(0, sys.argv[1])
from esa import q
import pandas as pd
pd.set_option('display.max_rows',500)
d=sys.argv[2]
a=q("SELECT * FROM gaiadr4.gaia_source WHERE source_id IN (1565090038328509696,1563591988094487424,1563588822704413056,1565090003967879424)", d+'/gaia_source_ref.csv')
print(a.set_index('source_id').T.to_string())
