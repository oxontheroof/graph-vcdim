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
data['time'] = data['time-kbg'] - data['time-read']
data['prod-nhd'] = data['kbg-vis'] * data['nhighdeg']
data['prod-bsize'] = data['kbg-vis'] * data['kbg-bsize'] / 2
data['prod-kbgnhd'] = data['kbg-vis'] * data['kbg-nhdeg']
data['prod-deg'] = data['kbg-vis'] * data['kbg-deg']

data[x] = data[x] #.map(lambda v: 1 + 20*v**2)
data[y] = data[y] #.map(lambda v: m.log(v+1))
data['log_z'] = data[z].map(lambda v: m.log(v+1)/m.log(10))

labels={
        'nhighdeg': "$\mbox{number } h \mbox{ of nodes with degree } \ge 2^{VCdim}$",
        'time-kbg': "$\mbox{computation time (s)}$",
        'prod-bsize': "$x=\mbox{number of visited shattered sets } \\times \mbox{ average ball size }/2$",
        'nshat-all': "$\mbox{number}\mbox{ of shattered sets}$",
        'nshat-vis': "$\mbox{number}\mbox{ of visited shattered sets}$",
        'kbg-vis': "$\mbox{number}\mbox{ of shattered sets visited by }KBG$",
        'nshat-hd': "$\mbox{number } x \mbox{ of shattered sets among nodes with degree} \ge 2^{VCdim}$",
}
labs = {}
for k in data.keys() : labs[k] = k
for k in labels.keys() : labs[k] = labels[k]

fig = px.scatter(data, x=x, y=y, hover_name='graph',
                 size='log_z', size_max=25,
                 color='VC-dim',
                 log_x=True, log_y=True,
                 labels=labs,
                 )

fig.update_layout(legend_title_text='VC-dim')
fig.update_xaxes(title_text=labs[x])
fig.update_yaxes(title_text=labs[y])


# fig.add_trace(go.Scatter(x=[1,900000000], y=[1,900000000**0.6667], mode='lines',
#                          name='$s^{2/3}$',
#                          legend="legend2",
#                          line=dict(color='gray', width=1))
# )

x_lin=2e4
y_lin=0.01
x2=40e9
# fig.add_trace(go.Scatter(x=[x_lin,x2], y=[y_lin,x2/x_lin*y_lin], mode='lines',
#                          name="$ x / " + str(int(x_lin/y_lin)) + "$",
#                          legend="legend2",
#                          line=dict(color='gray', width=1))
# )
fig.add_trace(go.Scatter(x=[data[x].min(),data[x].max()],
                         y=[data[x].min(),data[x].max()], mode='lines',
                         name="$y = x$",
                         legend="legend2",
                         line=dict(color='gray', width=1))
)


fig.update_layout(
#    xaxis_range=[-0.2,4.2],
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
