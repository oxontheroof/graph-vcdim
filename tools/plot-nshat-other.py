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

data['time'] = data['time-kbg'] - data['time-read']
data['prod-nhd'] = data['kbg-vis'] * data['nhighdeg']
data['prod-bsize'] = data['kbg-vis'] * data['kbg-bsize']
data['prod-kbgnhd'] = data['kbg-vis'] * data['kbg-nhdeg']
data['prod-deg'] = data['kbg-vis'] * data['kbg-deg']

data['VC-dim'] = data['VCdim'].astype(str)

data[x] = data[x] #+0.0001 #.map(lambda v: 1 + 20*v**2)
data[y] = data[y] #+0.0001 #.map(lambda v: m.log(v+1))
data['log_z'] = data[z].map(lambda v: m.log10(v+1)**2)
#data['log_z'] = data[z]


labels={
        'nhighdeg': "$\mbox{number } h \mbox{ of nodes with degree } \ge 2^{VCdim}$",
        'time': "computation time (s)",
        'nshat-all': "$\mbox{number}\mbox{ of shattered sets}$",
        'nshat-vis': "$\mbox{number}\mbox{ of visited shattered sets}$",
        'nshat-hd': "$\mbox{number } s \mbox{ of shattered sets among nodes with degree } \ge 2^{VCdim}$",
}
labs = {}
for k in data.keys() : labs[k] = k
for k in labels.keys() : labs[k] = labels[k]

# fig = px.scatter(data, x=x, y=y, hover_name='graph',
#                  size='log_z', size_max=25,
#                  color='VC-dim',
#                  log_x=True, log_y=True,
#                  labels=labs,
#                  )

fig = go.Figure(data=[go.Scatter(
    x=data[x], #*data['nhighdeg'],
    y=data[y],
    text=data["graph"],
    mode='markers',
    marker=dict(size=data['log_z'],
                sizeref=data['log_z'].max()/25**2,#data['log_z'].max()/25,
                sizemode="area",#"diameter",
                color=data['VCdim'].map(lambda d:
                                    "hsva(%d%%,100%%,100%%,70%%)" % int(d/.08)),
                ),
    #trendline="ols", trendline_options=dict(log_x=True, log_y=True),
)])

fig.update_layout(legend_title_text='VC-dim')
fig.update_xaxes(title_text=labs[x], type="log")
fig.update_yaxes(title_text=labs[y], type="log")


# fig.add_trace(go.Scatter(x=[2000,100000000], y=[1,5000], mode='lines',
#                          name='$s/5000$',
#                          legend="legend2",
#                          line=dict(color='gray', width=1))
# )

x_lin=3e4
y_lin=0.01
x2=40e9
fig.add_trace(go.Scatter(x=[x_lin,x2], y=[y_lin,x2/x_lin*y_lin], mode='lines',
                         name='/ ' + str(x_lin/y_lin),
                         legend="legend2",
                         line=dict(color='gray', width=1))
)

#results = px.get_trendline_results(fig)
#results = results.iloc[0]["px_fit_results"].summary()
#print(results)

fig.update_layout(
#    xaxis_range=[2.5,7],
    width=600,
    height=400,
    legend=dict(),
    legend2=dict(
        #orientation="h", yanchor="bottom", y=1.01, xanchor="right", x=1,
        y=0.575,
        #itemsizing='trace', # width of line in legend
    ),
    margin=dict(l=0, r=0, t=0, b=0),
)
#fig.update_traces(line=dict(width=1)) # width of line in legend

fig.show()

from sklearn.linear_model import LinearRegression
import numpy as np

x = np.array(data[x].map(lambda v: m.log(v)))
x.resize((len(x), 1))
y = data[y].map(lambda v: m.log(v))

reg = LinearRegression().fit(x, y)
print("score=%f coef=%f const=%f"
      %(reg.score(x, y), reg.coef_[0], reg.intercept_))

fig.write_image("/tmp/mathjax-loading-pb.pdf")
time.sleep(1)

fig.write_image(outfile)
