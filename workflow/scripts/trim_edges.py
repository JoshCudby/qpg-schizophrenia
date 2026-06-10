import logging
import re
import argparse

from common.logging_utils import setup_logging

log = logging.getLogger("pipeline")

_EDGE_RE = re.compile(r'^L\t(\S+)\t[+-]\t(\S+)\t[+-].*EC:i:(\d+)')
_NODE_SC_RE = re.compile(r'SC:f:(\d+(?:\.\d+)?)')
_L_PLUS_PLUS = re.compile(r'^L\t\S+\t\+\t\S+\t\+')
_L_DST_NAME = re.compile(r'^L\t\S+\t[+-]\t(\S+)\t[+-]')


def parse_gfa(lines: list[str]) -> tuple[dict, list, dict, dict]:
    """Parse GFA lines into mutable node and edge data structures.

    Returns:
        node: dict mapping node name to its S-line string (or None if culled).
        edge: list of L-line strings (entry set to None when culled).
        edge_in: dict mapping node name to list of edge indices entering it.
        edge_out: dict mapping node name to list of edge indices leaving it.
    """
    node = {}
    edge = []
    edge_in = {}
    edge_out = {}

    for line in lines:
        line = line.rstrip('\n')
        if re.match(r'^S\t', line):
            parts = line.split('\t')
            node[parts[1]] = line
        elif re.match(r'^L\t', line):
            parts = line.split('\t')
            n1, s1, n2, s2 = parts[1], parts[2], parts[3], parts[4]
            idx = len(edge)
            edge.append(line)
            if s1 == '+':
                edge_out.setdefault(n1, []).append(idx)
            else:
                edge_in.setdefault(n1, []).append(idx)
            if s2 == '+':
                edge_in.setdefault(n2, []).append(idx)
            else:
                edge_out.setdefault(n2, []).append(idx)

    return node, edge, edge_in, edge_out


def edge_info(edge_line: str) -> tuple[str | None, str | None, int | None]:
    """Extract source node, destination node, and EC count from an L-line."""
    m = _EDGE_RE.search(edge_line)
    if m:
        return m.group(1), m.group(2), int(m.group(3))
    return None, None, None


def node_depth(node_line: str) -> float:
    """Return the SC sequence coverage value from an S-line, or 0.0 if absent."""
    m = _NODE_SC_RE.search(node_line)
    return float(m.group(1)) if m else 0.0


def count_valid_routes(
    node: dict, edge: list, edge_in: dict, edge_out: dict,
    min_node_depth: float, min_edge_depth: int
) -> tuple[dict, dict]:
    """Count valid incoming and outgoing edges for each node above depth thresholds.

    An edge is valid when both its endpoint nodes meet min_node_depth and its
    EC tag meets min_edge_depth.

    Returns route_in and route_out dicts mapping node name to valid edge count.
    """
    route_in = {}
    route_out = {}

    for n in sorted(node):
        route_in[n] = 0
        route_out[n] = 0

        for e in edge_in.get(n, []):
            if edge[e] is None:
                continue
            n1, n2, ec = edge_info(edge[e])
            if n1 is None:
                continue
            d1 = node_depth(node[n1]) if n1 in node else 0.0
            d2 = node_depth(node[n2]) if n2 in node else 0.0
            if d1 >= min_node_depth and d2 >= min_node_depth and ec >= min_edge_depth:
                route_in[n] += 1

        for e in edge_out.get(n, []):
            if edge[e] is None:
                continue
            n1, n2, ec = edge_info(edge[e])
            if n1 is None:
                continue
            d1 = node_depth(node[n1]) if n1 in node else 0.0
            d2 = node_depth(node[n2]) if n2 in node else 0.0
            if d1 >= min_node_depth and d2 >= min_node_depth and ec >= min_edge_depth:
                route_out[n] += 1

    return route_in, route_out


def cull_zero_count_edges(
    node: dict, edge: list, edge_in: dict, edge_out: dict,
    route_in: dict, route_out: dict, protected: set
) -> None:
    """Remove edges with EC=0 where both endpoints have valid alternative routes.

    Only removes an edge when both its source and destination nodes each still
    have at least one valid in-edge and one valid out-edge after removal,
    ensuring no node becomes isolated. Protected nodes are never involved.
    """
    for n in sorted(node):
        if not (route_in.get(n, 0) and route_out.get(n, 0)):
            continue

        for e in edge_in.get(n, []) + edge_out.get(n, []):
            if edge[e] is None:
                continue
            n1, n2, ec = edge_info(edge[e])
            if n1 is None:
                continue
            if n1 in protected or n2 in protected:
                continue
            if (ec == 0 and
                    route_in.get(n1, 0) and route_out.get(n1, 0) and
                    route_in.get(n2, 0) and route_out.get(n2, 0)):
                log.warning("Cull edge %s to %s", n1, n2)
                log.warning("Edge: %d %s", e, edge[e])
                edge[e] = None


def cull_isolated_nodes(
    node: dict, edge: list, edge_in: dict, edge_out: dict,
    route_in: dict, route_out: dict,
    level: int, min_node_depth: float, min_edge_depth: int, protected: set
) -> None:
    """Remove nodes that have no valid routes in or out, with configurable aggressiveness.

    A node is a candidate for removal when route_in and route_out are both
    zero. The level parameter controls how strictly the surrounding graph must
    still be connected after removal:
      level == 2: all in-neighbours and all out-neighbours must retain routes
      level == 3: at least one side (in or out) must retain routes
      level > 3:  always cull (most permissive)
    """
    for n in sorted(node):
        if n in protected:
            continue
        if route_in.get(n, 0) or route_out.get(n, 0):
            continue

        all_in_ok = True
        all_out_ok = True

        for e in edge_in.get(n, []):
            if edge[e] is None:
                continue
            outer_n1, _, _ = edge_info(edge[e])
            if outer_n1 is None:
                continue

            in_ok = False
            for e_out in edge_out.get(outer_n1, []):
                if edge[e_out] is None:
                    continue
                en1, en2, eec = edge_info(edge[e_out])
                if en1 is None:
                    continue
                if en1 == n:
                    in_ok = True
                    continue
                d1 = node_depth(node[en1]) if en1 in node else 0.0
                d2 = node_depth(node[en2]) if en2 in node else 0.0
                if d1 >= min_node_depth and d2 >= min_node_depth and eec >= min_edge_depth:
                    in_ok = True
            if not in_ok:
                all_in_ok = False

        for e in edge_out.get(n, []):
            if edge[e] is None:
                continue
            _, outer_n2, _ = edge_info(edge[e])
            if outer_n2 is None:
                continue

            out_ok = False
            for e_in in edge_in.get(outer_n2, []):
                if edge[e_in] is None:
                    continue
                en1, en2, eec = edge_info(edge[e_in])
                if en1 is None:
                    continue
                if en2 == n:
                    out_ok = True
                    continue
                d1 = node_depth(node[en1]) if en1 in node else 0.0
                d2 = node_depth(node[en2]) if en2 in node else 0.0
                if d1 >= min_node_depth and d2 >= min_node_depth and eec >= min_edge_depth:
                    out_ok = True
            if not out_ok:
                all_out_ok = False

        if level > 3:
            pass
        elif level > 2:
            if not (all_in_ok or all_out_ok):
                continue
        else:
            if not (all_in_ok and all_out_ok):
                continue

        log.warning("Cull node %s", n)
        for e in edge_in.get(n, []):
            if edge[e] is not None:
                log.warning("IN: %d %s", e, edge[e])
            edge[e] = None
        for e in edge_out.get(n, []):
            if edge[e] is not None:
                log.warning("OUT %d %s", e, edge[e])
            edge[e] = None
        node[n] = None


def merge_linear_chains(node: dict, edge: list, edge_in: dict, edge_out: dict,
                        protected: set) -> None:
    """Merge adjacent nodes connected by a single ++ edge into one longer node.

    Repeatedly scans for nodes with exactly one outgoing ++ edge leading to a
    node with exactly one incoming edge, concatenating their sequences and
    updating KC/LN/SC tags. Stops when no further merges are possible.
    """
    while True:
        merged = False
        for n1 in sorted(node):
            if node[n1] is None or n1 in protected:
                continue

            n1_out_count = 0
            n2 = None
            e_out = None
            for e in edge_out.get(n1, []):
                if edge[e] is not None:
                    e_out = e
                    m = _L_DST_NAME.match(edge[e])
                    if m:
                        n2 = m.group(1)
                    n1_out_count += 1

            if n1_out_count != 1 or n2 is None or n2 in protected:
                continue

            n2_in_count = 0
            e_in = None
            for e in edge_in.get(n2, []):
                if edge[e] is not None:
                    e_in = e
                    n2_in_count += 1

            if n2_in_count != 1 or e_in != e_out:
                continue

            if not _L_PLUS_PLUS.match(edge[e_in]):
                continue

            log.info("Merge %s -> %s", n1, n2)

            n1_fields = node[n1].split('\t')
            n2_fields = node[n2].split('\t')
            n1_fields[2] += n2_fields[2]

            sc_field_idx = 0
            merged_ln = 0
            merged_kc = 0
            for i in range(3, len(n1_fields)):
                if n1_fields[i].startswith('LN:'):
                    merged_ln = len(n1_fields[2])
                    n1_fields[i] = f"LN:i:{merged_ln}"
                elif n1_fields[i].startswith('KC:'):
                    m1 = re.search(r'KC:i:(\d+)', n1_fields[i])
                    merged_kc = int(m1.group(1)) if m1 else 0
                    for tag in n2_fields[3:]:
                        if tag.startswith('KC:'):
                            m2 = re.search(r'KC:i:(\d+)', tag)
                            if m2:
                                merged_kc += int(m2.group(1))
                    n1_fields[i] = f"KC:i:{merged_kc}"
                elif 'SC:' in n1_fields[i]:
                    sc_field_idx = i

            if sc_field_idx and merged_ln > 0:
                n1_fields[sc_field_idx] = f"SC:f:{merged_kc / merged_ln}"

            node[n1] = '\t'.join(n1_fields)

            edge[e_in] = None
            edge_out[n1] = []

            for e in edge_out.get(n2, []):
                if edge[e] is None:
                    continue
                edge_fields = edge[e].split('\t')
                if edge_fields[1] == n2:
                    edge_fields[1] = n1
                else:
                    edge_fields[3] = n1
                edge[e] = '\t'.join(edge_fields)
                edge_out[n1].append(e)

            node[n2] = None
            merged = True
            break

        if not merged:
            break


def run(gfa_path: str, output_path: str, level: int, min_node_depth: float,
        min_edge_depth: int, protected: set) -> None:
    """Trim and simplify a GFA graph, writing the result to output_path."""
    log.info("level=%d min_node_depth=%s min_edge_depth=%d", level, min_node_depth, min_edge_depth)
    log.info("protected nodes: %s", sorted(protected))

    with open(gfa_path, 'r') as f:
        lines = f.readlines()
    node, edge, edge_in, edge_out = parse_gfa(lines)

    if log.isEnabledFor(logging.DEBUG):
        for n in sorted(node):
            log.debug("NODE\t%s", n)
            for e in edge_in.get(n, []):
                log.debug("IN %d\t%s", e, edge[e])
            for e in edge_out.get(n, []):
                log.debug("OUT %d\t%s", e, edge[e])

    route_in, route_out = count_valid_routes(
        node, edge, edge_in, edge_out, min_node_depth, min_edge_depth)

    cull_zero_count_edges(node, edge, edge_in, edge_out, route_in, route_out, protected)

    if level > 1:
        cull_isolated_nodes(node, edge, edge_in, edge_out, route_in, route_out,
                            level, min_node_depth, min_edge_depth, protected)
        merge_linear_chains(node, edge, edge_in, edge_out, protected)

    with open(output_path, 'w') as f:
        f.write("H\tVN:Z:1.0\n")
        for n in sorted(node):
            if node[n] is not None:
                f.write(f'{node[n]}\n')
        for e in edge:
            if e is not None:
                f.write(f'{e}\n')


def main():
    """Trim and simplify a GFA graph by culling low-evidence edges and nodes."""
    setup_logging()
    parser = argparse.ArgumentParser(
        description="Trim a GFA graph by culling low-evidence edges and isolated nodes."
    )
    parser.add_argument("gfa",    help="Input GFA file")
    parser.add_argument("output", help="Output trimmed GFA file")
    parser.add_argument("--level", type=int, default=2,
                        help="Aggressiveness level (2=conservative, >3=most aggressive)")
    parser.add_argument("--node-depth", type=float, default=0.0,
                        help="Minimum SC node depth (default: 0)")
    parser.add_argument("--edge-depth", type=int, default=0,
                        help="Minimum EC edge depth (default: 0)")
    parser.add_argument("--diagnostic-nodes", nargs="*", default=[],
                        help="Node names to protect from culling")
    args = parser.parse_args()
    run(args.gfa, args.output, args.level, args.node_depth, args.edge_depth,
        set(args.diagnostic_nodes))


try:
    setup_logging(                                               # type: ignore[name-defined]
        stdout_path=snakemake.log.stdout,                       # type: ignore[name-defined]
        stderr_path=snakemake.log.stderr,                       # type: ignore[name-defined]
    )
    run(                                                         # type: ignore[name-defined]
        snakemake.input.gfa,                                    # type: ignore[name-defined]
        snakemake.output[0],                                    # type: ignore[name-defined]
        snakemake.params.level,                                 # type: ignore[name-defined]
        snakemake.params.node_depth,                            # type: ignore[name-defined]
        snakemake.params.edge_depth,                            # type: ignore[name-defined]
        set(snakemake.params.diagnostic_nodes),                 # type: ignore[name-defined]
    )
except NameError:
    main()
