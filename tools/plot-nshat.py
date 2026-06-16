import sys
import time
import math as m
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go


infile = sys.argv[1]
x = sys.argv[2]
y = sys.argv[3]
outfile = sys.argv[4]

data = pd.read_csv(infile)

#data[x] = df[x].map(lambda x: x - (x*10/100))

data['VC-dim'] = data['VCdim'].astype(str)
data['time'] = data['time-kbg'] - data['time-read']
#data['d'] = data.apply(lambda row: m.log(data['time']) / m.log(data['nhighdeg']), axis=1)

data[x] = data[x] + 1 #.map(lambda v: m.log(v+1))
data[y] = data[y] + 1 #.map(lambda v: m.log(v+1))

fig = px.scatter(data, x=x, y=y, hover_name='graph', color='VC-dim',
                 log_x=True, log_y=True, #size='VCdim',
                 #trendline="ols", trendline_options=dict(log_x=True, log_y=True)
#, size=np.maximum(zer, z)
                 labels={
                     'nhighdeg': "$\mbox{number } h \mbox{ of nodes with degree } \ge 2^{VCdim}$",
                     'nshat-vis': "$\mbox{number of visited shattered sets}$",
                 },
)

#results = px.get_trendline_results(fig)
#results = results.iloc[0]["px_fit_results"].summary()
#print(results)

ball=1 #name='$'+str(ball)+'*x^2$',
fig.add_trace(go.Scatter(x=[1,10000], y=[ball*1,ball*10000**2], mode='lines',
                         name='$h^2$',
                         legend="legend2",
                         line=dict(color='gray', width=1)))
fig.add_trace(go.Scatter(x=[1,10000], y=[ball*1,ball*10000**1.5], mode='lines',
                         name='$h^{1.5}$',
                         legend="legend2",
                         line=dict(color='gray', width=1, dash="dash")))
fig.add_trace(go.Scatter(x=[1,10000], y=[1,10000**1.1], mode='lines',
                         name='$h^{1.1}$',
                         legend="legend2",
                         line=dict(color='gray', width=1, dash="dot")))

#fig.update_xaxes(title_text=xfile)
#fig.update_yaxes(title_text=yfile)
fig.update_layout(
    xaxis_range=[-0.2,4.2],
    width=600,
    height=400,
    legend2=dict(y=0.575),
    margin=dict(l=0, r=0, t=0, b=0),
)

#fig.show()

fig.write_image("/tmp/mathjax-loading-pb.pdf")
time.sleep(1)

fig.write_image(outfile)
