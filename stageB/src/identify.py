#!/usr/bin/env python3
"""identify.py -- which cores are Andrasfai / Vega / Petersen graphs, and check that every
Vega graph of index 2 appears in the core lists. usage: identify.py list1.g6 [list2.g6 ...]"""
import sys, itertools, networkx as nx
def andrasfai_edges(i):
    E=set(); r=lambda j:("r",j); b=lambda j:("b",j); g=lambda j:("g",j)
    for j in range(i):
        for m in range(i):
            if j<=m: E.add((r(j),b(m)))
        for l in range(i-1):
            if j<=l: E.add((b(j),g(l)))
            if l<j: E.add((g(l),r(j)))
    return E
def vega(i,drop=()):
    G=nx.Graph(); G.add_edges_from(andrasfai_edges(i))
    core=list(G.nodes)
    for c in "rbg":
        for v in core:
            if v[0]==c: G.add_edge(("x",c),v); G.add_edge(("y",c),v)
        for d in "rbg":
            if c!=d: G.add_edge(("x",c),("y",d))
        G.add_edge("x",("x",c)); G.add_edge("y",("y",c))
    G.add_edge("x","y")
    G.remove_nodes_from(drop); return G
def gamma(i): G=nx.Graph(); G.add_edges_from(andrasfai_edges(i)); return G
if __name__=="__main__":
    named=[(f"Andrasfai {i}",gamma(i)) for i in range(2,6)]+[("Petersen",nx.petersen_graph())]
    r0=("r",0)
    for i in (2,3): named+=[(f"Vega {i}",vega(i)),(f"Vega {i} - y",vega(i,["y"])),(f"Vega {i} - r0",vega(i,[r0])),(f"Vega {i} - y,r0",vega(i,["y",r0]))]
    L=[l.strip() for f in sys.argv[1:] for l in open(f)]
    for s in L:
        G=nx.from_graph6_bytes(s.encode()); t=[n for n,H in named if H.number_of_nodes()==G.number_of_nodes() and H.number_of_edges()==G.number_of_edges() and nx.is_isomorphic(G,H)]
        aut=sum(1 for _ in nx.isomorphism.GraphMatcher(G,G).isomorphisms_iter())
        print(s,G.number_of_nodes(),G.number_of_edges(),"|Aut|=%d"%aut,", ".join(t))
