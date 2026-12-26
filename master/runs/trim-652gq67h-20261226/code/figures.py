"""Local publication tables, distributions and coloured unrooted cladograms."""
from collections import defaultdict
from html import escape
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle

mpl.rcParams.update({"font.family":"DejaVu Sans","pdf.fonttype":42,"svg.fonttype":"none",
                     "svg.hashsalt":"support3","axes.spines.top":False,"axes.spines.right":False})
INK="#182f40"
MUTED="#536974"
TEAL="#00786b"
COLORS=["#687a89","#087e83","#ba592e"]
TITLES=["Historical","Representatives","After trimAl"]
PALETTE=["#0072B2","#D55E00","#008963","#955399","#DB9E12","#467C8C","#AA475B",
         "#427D36","#5964B0","#AC6650","#5F5532","#369DC6","#9B395A","#676D3E","#5E4278"]


def keycolors(labels):
    one={name:PALETTE[i%len(PALETTE)] for i,name in enumerate(sorted({v[0] for v in labels.values()}))}
    by_binding=defaultdict(set)
    for a,b in labels.values():
        by_binding[b].add(a)
    two={b:(one[next(iter(c))] if len(c)==1 and b!="not tested" else "#9EABB1")
         for b,c in by_binding.items()}
    return one,two


def draw_tree(path,tree,title,labels):
    """Vector topology with leaf tracks and branch tooltips. No metric axis."""
    n=len(tree.get_terminals())
    w,h=1460,175+20*n
    lines=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<style>text{font-family:Helvetica,Arial,sans-serif} path:hover{stroke:#d55e00;stroke-width:3}</style>']
    def txt(x,y,s,size=13,color=INK,bold=400):
        lines.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{bold}">{escape(str(s))}</text>')
    txt(30,39,title,26,INK,700)
    txt(30,67,"Unrooted topology shown from the file origin. Horizontal lengths are schematic. Hover over an internal edge for ID and SH-aLRT / UFBoot.",16)
    txt(30,94,"Teal edges meet both thresholds (80 / 95). Grey edges miss at least one. Dashed edges have no labels. Coloured tracks show workbook labels.",15,MUTED)
    for x,label in [(30,"TOPOLOGY"),(792,"ACCESSION"),(965,"Cluster_primary"),(1240,"Binding_group_primary")]:
        txt(x,127,label,15,INK,700)
    track=keycolors(labels)
    coord={}
    depth={}
    i=0
    for c in tree.find_clades(order="postorder"):
        if c.is_terminal():
            y=150+20*i
            i+=1
            depth[c]=0
            if i%2==0:
                lines.append(f'<rect x="788" y="{y-10}" width="650" height="20" fill="#f5f8f9"/>')
            txt(792,y+4,c.name)
            for k,x in enumerate((939,1214)):
                v=labels[c.name][k]
                lines.append(f'<rect x="{x}" y="{y-9.7}" width="18" height="19.4" fill="{track[k][v]}"/>')
                txt(x+26,y+4,v)
        else:
            y=(coord[c.clades[0]]+coord[c.clades[-1]])/2
            depth[c]=1+max(depth[v] for v in c.clades)
        coord[c]=y
    def x(c):
        return 770-740*depth[c]/depth[tree.root]
    for c in tree.get_nonterminals():
        lines.append(f'<path d="M{x(c)} {coord[c.clades[0]]} V{coord[c.clades[-1]]}" stroke="#a6b4bd" fill="none"/>')
        for child in c.clades:
            color,stroke,dash,info="#bfccd2",1,"",child.name
            if not child.is_terminal():
                p=child.pair
                info=child.eid+("   %g / %g"%p if p else "   unlabelled")
                if p:
                    color,stroke=(TEAL,2.4) if p[0]>=80 and p[1]>=95 else ("#586b78",1.35)
                else:
                    dash='stroke-dasharray="3 2"'
            lines.append(f'<path d="M{x(c)} {coord[child]} H{x(child)}" stroke="{color}" stroke-width="{stroke}" {dash}><title>{escape(info)}</title></path>')
    lines.append("</svg>")
    with path.open("x",encoding="utf-8") as f:
        f.write("\n".join(lines))


def summary_figure(out,rows,edges):
    fig=plt.figure(figsize=(12,7.7),facecolor="white")
    fig.text(.07,.928,"Support across labelled internal edges",fontsize=21,weight="bold",color=INK)
    fig.text(.07,.877,"Each step counts edges at or above the displayed score. Missing pairs are excluded, never assigned a score.",color=MUTED,fontsize=11)
    for j,(metric,threshold,title) in enumerate([("sh",80,"SH-aLRT"),("uf",95,"UFBoot")]):
        ax=fig.add_axes([.078+.481*j,.455,.398,.31])
        ax.set_title(title,loc="left",fontsize=14,color=INK,weight="bold",pad=11)
        ax.set(xlim=(0,100),ylim=(0,103),xticks=[0,20,40,60,80,100],yticks=[0,25,50,75,100])
        ax.set_xlabel("Support score (%)",color=MUTED)
        if not j:
            ax.set_ylabel("Edges at or above score (%)",color=MUTED)
        ax.tick_params(labelsize=9,colors=MUTED,length=0,pad=5)
        ax.spines["left"].set_visible(False)
        ax.spines["bottom"].set_color("#cbd6dc")
        ax.grid(axis="y",color="#dce5e9",lw=.7)
        ax.axvline(threshold,color="#687a89",ls=":",lw=1.4)
        ax.text(threshold,104,str(threshold),ha="center",color=MUTED,size=9)
        for i,row in enumerate(rows):
            vals=[e[metric] for e in edges if e["tree"]==row["tree"] and e[metric]!=""]
            x=sorted({0,100,*vals})
            y=[100*sum(a>=v for a in vals)/len(vals) for v in x]
            ax.step(x,y,where="pre",lw=2,color=COLORS[i],ls=("--","-","-.")[i])
    xs=[.07,.29,.413,.537,.657,.77,.886]
    for x,s in zip(xs,["Tree","Labelled / all","SH median","UF median","SH ≥ 80","UF ≥ 95","Both"]):
        fig.text(x,.322,s,fontsize=10,color=MUTED,weight="bold")
    for i,r in enumerate(rows):
        y=.268-i*.059
        fig.add_artist(Rectangle((.06,y-.015),.91,.052,transform=fig.transFigure,facecolor="#f1f6f7" if i!=1 else "#ffffff"))
        data=[f"{TITLES[i]} ({r['leaves']})",f"{r['labelled']} / {r['internal']}",f"{r['sh_median']:g}",f"{r['uf_median']:g}",
              str(r["sh80"]),str(r["uf95"]),f"{r['both']} ({r['both_pct']:.1f}%)"]
        for k,(x,s) in enumerate(zip(xs,data)):
            fig.text(x,y,s,size=10.5,color=INK if k else COLORS[i],weight="bold" if k in (0,6) else "normal")
    warnings=[TITLES[i] for i,r in enumerate(rows) if r["nonconvergence_warning"]]
    note=("Bootstrap nonconvergence: "+", ".join(warnings)+". ") if warnings else ""
    fig.text(.07,.079,note+"The populations of internal edges differ. Use matched.csv for exact split comparisons.",fontsize=9.5,color=MUTED)
    for suffix in ["pdf","png"]:
        fig.savefig(out/("support."+suffix),dpi=180)
    plt.close(fig)


def matrix(out,groups):
    fields=list(dict.fromkeys(x["field"] for x in groups))
    names=["old","projected","raw","trim"]
    fig=plt.figure(figsize=(13,8.4),facecolor="white")
    fig.text(.045,.933,"Do workbook labels form a single unrooted split?",fontsize=20,weight="bold",color=INK)
    fig.text(.045,.885,"Each cell shows the number of leaves with the label. Projection keeps only shared accessions on the historical topology.",color=MUTED,fontsize=11)
    colors={"intact":"#beeadf","split":"#f8d6c3","untestable":"#e6ebf0","absent":"#f8fafb"}
    for i,(key,title) in enumerate(zip(colors,["Intact","Split","Too few leaves","Absent"])):
        x=.048+i*.15
        fig.add_artist(Rectangle((x,.824),.019,.024,transform=fig.transFigure,color=colors[key]))
        fig.text(x+.026,.826,title,size=10,color=INK)
    fig.text(.675,.827,"●   Both support thresholds met",size=10,color=TEAL)
    for f,field in enumerate(fields):
        ax=fig.add_axes([.044+f*.49,.117,.433,.657])
        ax.set(xlim=(0,8),ylim=(15, -1.5))
        ax.axis("off")
        ax.text(0,-1.1,field,size=13,weight="bold",color=INK,va="center")
        for j,v in enumerate(["Old","Projected","Raw","Trim"]):
            ax.text(3.55+1.24*j,-.15,v,ha="center",size=9,color=MUTED)
        group={(r["label"],r["tree"]):r for r in groups if r["field"]==field}
        for i,label in enumerate(sorted({key[0] for key in group})):
            y=i+.74
            ax.text(0,y,label,color=INK,size=9.8,va="center")
            for j,name in enumerate(names):
                row=group[label,name]
                x=3.55+1.24*j
                ax.add_patch(Rectangle((x-.59,y-.445),1.18,.89,color=colors[row["topology"]]))
                ax.text(x,y,str(row["n"]),size=10.5,ha="center",va="center",color=INK)
                if row["dual"]==1 and name!="projected":
                    ax.plot(x+.406,y,"o",ms=4,color=TEAL)
    fig.text(.045,.068,"A coloured cell describes topology only. Projected paths are not assigned a new support score. ‘not tested’ is a workbook category.",color=MUTED,size=10)
    for suffix in ["pdf","png"]:
        fig.savefig(out/("groups."+suffix),dpi=180)
    plt.close(fig)


def render(output,trees,labels,groups,summary,edges):
    summary_figure(output,summary,edges)
    matrix(output,groups)
    for name,title in zip(("old","raw","trim"),TITLES):
        draw_tree(output/(name+".svg"),trees[name],title+"  /  "+str(len(trees[name].get_terminals()))+" leaves",labels)
