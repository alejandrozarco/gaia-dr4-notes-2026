import re,sys,pandas as pd
h=open(sys.argv[1]).read()
rows=re.findall(r'<tr>\s*<th>(.*?)</th>(.*?)</tr>',h,re.S)
out={}
for k,v in rows:
    vals=[x.strip() for x in re.findall(r'<td>(.*?)</td>',v,re.S)]
    out[k]=vals
df=pd.DataFrame(out); df.to_csv(sys.argv[2],index=False)
pd.set_option('display.max_rows',300); print(df.T.to_string())
