import pandas as pd
import subprocess
import io as io
import plotly.express as px
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import argparse
import os

argument_parser = argparse.ArgumentParser(description="Plot VAFs from shared TSV file")
argument_parser.add_argument("--file_id", help="dx file ID of shared variant tsv file", nargs='+',required=False)
argument_parser.add_argument("--folder", help="name of shared variant tsv file", type=str, required=False)
argument_parser.add_argument("--freemix", help="freemix value seen for contamination", type=float)

# for id in list_of_ids, read tsv file
args = argument_parser.parse_args()
df=pd.DataFrame()
if args.file_id:
    bands_to_add = len(args.file_id)
    for file_id in args.file_id:
        try:
            cmd = (
                f"dx cat {file_id} "
                    )
            output = subprocess.run(cmd, shell=True,
                                        capture_output=True, check=False)
            sample = pd.read_csv(io.BytesIO(output.stdout), sep="\t")

            cmd_2 = (
                f"dx describe --name {file_id} "
                    )
            output_2 = subprocess.run(cmd_2, shell=True,
                                        capture_output=True, check=False)
            file_name = output_2.stdout.decode().strip()
        except Exception as e:
            print(f"Error processing file ID {file_id}: {e}")
            print(f"If running locally, check if you are logged into DNAnexus and have access to the file.")
            quit()
        print(sample)
        sample["file"] = file_name.replace(".tsv", "")
        sample["name_a"] = file_name.split("__vs__")[0].split("-")[1]
        sample["name_b"] = file_name.split("__vs__")[1].split("-")[1]
        sample["file"]=sample["name_a"]+"__vs__"+sample["name_b"]
        # plot vafs
        df_a = pd.DataFrame()
        df_a= pd.concat([df_a,sample[["name_a", "af_a", "file"]]], axis=0, ignore_index=False)
        df_a["af"] = df_a["af_a"]
        df_a["name"] = df_a["name_a"]
        df_b = pd.DataFrame()
        df_b= pd.concat([df_b,sample[["name_b", "af_b", "file"]]], axis=0, ignore_index=False)
        df_b["af"] = df_b["af_b"]
        df_b["name"] = df_b["name_b"]
        df_combined = pd.concat([df_a[["name", "af", "file"]], df_b[["name", "af", "file"]]], axis=0, ignore_index=True)
        df = pd.concat([df, df_combined], axis=0, ignore_index=True)
elif args.folder:
    # find folder with name args.folder locally and read all tsv files in that folder
    if os.path.isdir(args.folder):
        bands_to_add = 0
        for file in os.listdir(args.folder):
            if file.endswith(".tsv"):
                bands_to_add += 1
                try:
                    sample = pd.read_csv(os.path.join(args.folder, file), sep="\t")
                    file_name = file.replace(".tsv", "")
                except Exception as e:
                    print(f"Error processing file {file}: {e}")
                    quit()
                print(sample)
                sample["file"] = file_name
                sample["name_a"] = file_name.split("__vs__")[0]
                sample["name_b"] = file_name.split("__vs__")[1]
                sample["file"]=sample["name_a"]+"__vs__"+sample["name_b"]
                # plot vafs
                df_a = pd.DataFrame()
                df_a= pd.concat([df_a,sample[["name_a", "af_a", "file"]]], axis=0, ignore_index=False)
                df_a["af"] = df_a["af_a"]
                df_a["name"] = df_a["name_a"]
                df_b = pd.DataFrame()
                df_b= pd.concat([df_b,sample[["name_b", "af_b", "file"]]], axis=0, ignore_index=False)
                df_b["af"] = df_b["af_b"]
                df_b["name"] = df_b["name_b"]
                df_combined = pd.concat([df_a[["name", "af", "file"]], df_b[["name", "af", "file"]]], axis=0, ignore_index=True)
                df = pd.concat([df, df_combined], axis=0, ignore_index=True)
else:
    print("Please provide either --file_id or --folder argument.")
    quit()


fig = make_subplots(
    rows=2, 
    cols=2,
    column_widths=[0.70, 0.40],
    row_heights=[0.70, 0.30],
    specs=[[{"type": "xy", "rowspan": 2}, None ],
           [None, {"type": "table"}]],
)

fig_plot = px.strip(df, x = "file", y = "af",  color="name",
                 template="simple_white", width=1500, height=900)

fig_plot.update_traces(marker=dict(size=8))


contam_data = {
    " ": ["source_ref_hom", "source_het_B", "source_hom_B"],
    "recipient_ref_hom":[round((0*args.freemix)+(0*(1-args.freemix)),3),
                          round((0.5*args.freemix)+(0*(1-args.freemix)),3),
                          round((1*args.freemix)+(0*(1-args.freemix)),3)],
    "recipient_het_B":[round((0*args.freemix)+(0.5*(1-args.freemix)),3),
                          round((0.5*args.freemix)+(0.5*(1-args.freemix)),3),
                          round((1*args.freemix)+(0.5*(1-args.freemix)),3)],
    "recipient_hom_B":[round((0*args.freemix)+(1*(1-args.freemix)),3),
                        round((0.5*args.freemix)+(1*(1-args.freemix)),3),
                        round((1*args.freemix)+(1*(1-args.freemix)),3)],
}
contam_df = pd.DataFrame(contam_data)


    # Select column by index position using iloc[]


fig.add_trace(
    go.Table(
        header=dict(values=list(contam_df.columns), fill_color="paleturquoise", align="left",
                    font=dict(color="black", size=15), height=40),
        cells=dict(values=[contam_df[col] for col in contam_df.columns], 
                   align="left",
                   fill=dict(color=['paleturquoise', 'white', 'white', 'white']),
                   font=dict(color=['black', 'black', 'black', 'black'], size=15),
                             height=40),
    ),
    row=2,
    col=2,
)


for trace in fig_plot.data:
    fig.add_trace(trace, row=1, col=1)

# Preserve side-by-side grouping
fig.update_layout(
    boxmode="group",
    template="simple_white",
    width=1600,
    height=900
)
fig.update_layout(
    margin=dict(l=80, r=10, t=100, b=80),
    title=dict(
        text="Shared variant B allele frequency per flagged pair",
        font=dict(size=35)
    ),
    xaxis=dict(
        title=dict(
            text="Flagged sample pair",
            font=dict(size=25)
        )
    ),
    yaxis=dict(
        title=dict(
            text="Shared variant allele frequency",
            font=dict(size=25)
        )
    ),
    legend=dict(
        title=dict(
            text="Sample name",
            font=dict(size=20)
        ),
        font=dict(size=16)
    )
)

fig.update_layout(legend=dict(
    yanchor="top",
    y=0.99,
    xanchor="right",
    x=0.80
))

fig.update_xaxes(tickfont=dict(size=14))
fig.update_yaxes(range = [0,1], tickfont=dict(size=14), showgrid=True,
                  tickvals=[0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1])

for index, content in contam_df.iterrows():
    if index == 0:
        bands=list(content.to_dict().values())
        for item in bands[1:4]:
            fig.add_shape(type="rect",y0=(item-0.01), y1=(item+0.01), x0=-0.5, x1=(bands_to_add-0.5), fillcolor="red", opacity=0.1)
    else:
        bands=list(content.to_dict().values())
        for item in bands[1:4]:
            fig.add_shape(type="rect",y0=(item-0.01), y1=(item+0.01), x0=-0.5, x1=(bands_to_add-0.5), fillcolor="blue", opacity=0.1)

fig.write_html(f"{file_name}_vaf_ranges.html")

