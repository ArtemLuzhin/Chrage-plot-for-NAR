import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.gridspec import GridSpec
import matplotlib.pyplot as plt
import re

#Arg (R) and Lys (K), +1; Glu (E) and Asp (D), −1; остальные 0

def charge_sum_slide_reverse(charge_list,window=1):
    out=[]
    #indexes=[x for x in range(0,len(charge_list),window)]
    for i in range(0, len(charge_list)):
        if (i-window)<0:
            c=sum(charge_list[0:i])
        else:
            c=sum(charge_list[i-window:i])
        out.append(c)
    return(out)

def charge(AA):
    if (AA == 'R' or AA == 'K'):
        return(1)
    if (AA == 'E' or AA == 'D'):
        return(-1)
    if AA == 'X':
        return(-2)
    else:
        return(0)

def charge_sum(charge_list,window=1):
    out=[]
    indexes=[x for x in range(0,len(charge_list),window)]
    for el in indexes:
        s=sum(charge_list[el:el+window])
        out.append(s)
    return(out)

def charge_sum_slide(charge_list,window=1):
    out=[]
    #indexes=[x for x in range(0,len(charge_list),window)]
    for i in range(0, len(charge_list)):
        c=sum(charge_list[i:i+window])
        out.append(c)
    return(out)


def charges(seq):
    charges_out=[]
    for el in seq:
        c=charge(el)
        charges_out.append(c)
    return(charges_out)

def load_seq(file):
    f = open(file, "r")
    seq=f.read()
    seq=seq.replace("_","")
    f.close()
    return(seq)

def get_positions(file):
    ind=[]
    f = open(file, "r")
    seq=f.read()
    for match in re.finditer("_",seq):
        ind.append(match.start())
    f.close()
    return(ind)

def positions_to_bins(pos,w):
    out=[]
    for el in pos:
        b=-(-el//w)
        b=b-1
        out.append(b)
    return(out)

pos_full=get_positions("Full.txt")
pos_full_CS=get_positions("TCOF_CS.txt")

full=load_seq("Full.txt")

full_CS=load_seq("TCOF_CS.txt")

# Graph with charge distribution with sliding window, window from 15 to 30 with step 1

plt.figure(figsize=(50, 150))
grid = GridSpec(36, 1)
for w in range(15,30,1):
    tmp=charge_sum_slide(charges(full_CS),window=w)
    plt.subplot(grid[w-1,0])
    plt.plot([x for x in range(len(tmp))], tmp,color='black')
    plt.ylabel('window size='+str(w))
    plt.fill_between([x for x in range(len(tmp))],0,max(tmp), alpha=0.05,color='magenta')
    plt.fill_between([x for x in range(len(tmp))],min(tmp),0, alpha=0.05,color='blue')
plt.savefig('charge_graph_TCOF_CS.svg')

plt.figure(figsize=(50, 150))
grid = GridSpec(36, 1)
for w in range(15,30,1):
    tmp=charge_sum_slide(charges(full),window=w)
    plt.subplot(grid[w-1,0])
    plt.plot([x for x in range(len(tmp))], tmp,color='black')
    plt.ylabel('window size='+str(w))
    plt.fill_between([x for x in range(len(tmp))],0,max(tmp), alpha=0.05,color='magenta')
    plt.fill_between([x for x in range(len(tmp))],min(tmp),0, alpha=0.05,color='blue')
plt.savefig('charge_graph_full.svg')

# Graph cgarge distribution with sliding window, fixed size window (25 AA)

plt.figure(figsize=(50, 150))
tmp=charge_sum_slide(charges(full_CS),window=25)
plt.plot([x for x in range(len(tmp))], tmp,color='black')
plt.ylabel('window size=25')
plt.fill_between([x for x in range(len(tmp))],0,max(tmp), alpha=0.05,color='magenta')
plt.fill_between([x for x in range(len(tmp))],min(tmp),0, alpha=0.05,color='blue')
plt.savefig('charge_graph_TCOF_CS.svg')

plt.figure(figsize=(50, 150))
tmp=charge_sum_slide(charges(full),window=25)
plt.plot([x for x in range(len(tmp))], tmp,color='black')
plt.ylabel('window size=25')
plt.fill_between([x for x in range(len(tmp))],0,max(tmp), alpha=0.05,color='magenta')
plt.fill_between([x for x in range(len(tmp))],min(tmp),0, alpha=0.05,color='blue')
plt.savefig('charge_graph_full.svg')
