import sys
import time
import math as m
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go


infile = sys.argv[1]
x = sys.argv[2]
y = sys.argv[3]
z = sys.argv[4]
outfile = sys.argv[5]

data = pd.read_csv(infile)

data['VC-dim'] = data['VCdim'].astype(str)

data[x] = data[x]+1 #.map(lambda v: 1 + 20*v**2)
data[y] = data[y]+1 #.map(lambda v: m.log(v+1))
data['log_z'] = data[z].map(lambda v: m.log(v+1)/m.log(10))

fig = px.scatter(data, x=x, y=y, hover_name='graph',
                 size='log_z', size_max=25,
                 color='VC-dim',
                 log_x=True,
                 log_y=True,
                 #trendline="ols", trendline_options=dict(log_x=True, log_y=True),
                 labels={
                     'nhighdeg': "$\mbox{number } h \mbox{ of nodes with } \deg\ge 2^{VCdim}$",
                     'nshat-vis': "$\mbox{number } s \mbox{ of visited shattered sets}$",
                     'nshat-hd': "$\mbox{number of shattered sets among nodes with } \deg\ge 2^{VCdim}$",
                 },
)
fig.add_trace(go.Scatter(x=[1,1200000], y=[1,1200000**1.5], mode='lines',
                         name='$s^{1.5}$',
                         legend="legend2",
                         line=dict(color='gray', width=1))
)

#results = px.get_trendline_results(fig)
#results = results.iloc[0]["px_fit_results"].summary()
#print(results)

fig.update_layout(
#    xaxis_range=[-0.2,4.2],
    width=600,
    height=400,
    legend2=dict(
        #orientation="h", yanchor="bottom", y=1.01, xanchor="right", x=1,
        y=0.575,
        #itemsizing='trace', # width of line in legend
    ),
    margin=dict(l=0, r=0, t=0, b=0),
)
#fig.update_traces(line=dict(width=1)) # width of line in legend

#fig.show()

fig.write_image("/tmp/mathjax-loading-pb.pdf")
time.sleep(1)

fig.write_image(outfile)
