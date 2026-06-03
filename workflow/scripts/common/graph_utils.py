import logging

import gfapy
import networkx as nx

log = logging.getLogger(__name__)


def estimate_copy_numbers(gfa: gfapy.Gfa, coverage: float) -> list[int]:
    """Estimate integer copy numbers for each segment from its SC sequence-coverage tag."""
    return [
        int(segment_line.get("SC") / coverage + 0.65)
        for segment_line in gfa.segments
    ]


def oriented_graph_with_copy_numbers(filename: str, coverage: float) -> nx.DiGraph:
    """Read a GFA into a directed graph with positive and negative oriented nodes.

    Each undirected GFA segment becomes two directed nodes (<name>_+ and <name>_-),
    weighted by estimated copy number from the SC coverage tag. Each GFA edge
    becomes two directed edges (forward and reverse-complement traversal).
    """
    gfa = gfapy.Gfa.from_file(filename, vlevel=0)
    copy_numbers = estimate_copy_numbers(gfa, coverage)
    log.info("Copy numbers: %s", [(gfa.segments[idx].name, copy_numbers[idx]) for idx in range(len(gfa.segments))])

    graph = nx.DiGraph()
    for index, segment_line in enumerate(gfa.segments):
        graph.add_node(f'{segment_line.name}_+', weight=copy_numbers[index], length=segment_line.LN)
        graph.add_node(f'{segment_line.name}_-', weight=copy_numbers[index], length=segment_line.LN)
    for edge_line in gfa.edges:
        src_seg = edge_line.sid1
        dst_seg = edge_line.sid2
        graph.add_edges_from([
            (f'{src_seg.name}_{src_seg.orient}', f'{dst_seg.name}_{dst_seg.orient}'),
        ])
        src_seg.invert()
        dst_seg.invert()
        graph.add_edges_from([
            (f'{dst_seg.name}_{dst_seg.orient}', f'{src_seg.name}_{src_seg.orient}'),
        ])
    return graph
