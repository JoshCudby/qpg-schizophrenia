import sys
import re

sys.stdout = open(snakemake.log[0], "w")
sys.stderr = open(snakemake.log[1], "w")
print('Starting trim_edges.py')


def parse_gfa(lines):
    node = {}      # node name -> S line
    edge = []      # L lines (entries set to None when culled)
    edge_in = {}   # node name -> list of edge indices entering the node
    edge_out = {}  # node name -> list of edge indices leaving the node

    for line in lines:
        line = line.rstrip('\n')
        if re.match(r'^S\t', line):
            parts = line.split('\t')
            name = parts[1]
            node[name] = line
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


_EDGE_RE = re.compile(r'^L\t(\S+)\t[+-]\t(\S+)\t[+-].*EC:i:(\d+)')
_NODE_SC_RE = re.compile(r'SC:f:(\d+(?:\.\d+)?)')


def edge_info(edge_line):
    m = _EDGE_RE.search(edge_line)
    if m:
        return m.group(1), m.group(2), int(m.group(3))
    return None, None, None


def node_depth(node_line):
    m = _NODE_SC_RE.search(node_line)
    return float(m.group(1)) if m else 0.0


def count_valid_routes(node, edge, edge_in, edge_out, min_node_depth, min_edge_depth):
    route_in = {}
    route_out = {}

    for n in sorted(node):
        route_in[n] = 0
        route_out[n] = 0

        for e in edge_in.get(n, []):
            if edge[e] is None:
                continue
            n1, n2, EC = edge_info(edge[e])
            if n1 is None:
                continue
            d1 = node_depth(node[n1]) if n1 in node else 0.0
            d2 = node_depth(node[n2]) if n2 in node else 0.0
            if d1 >= min_node_depth and d2 >= min_node_depth and EC >= min_edge_depth:
                route_in[n] += 1

        for e in edge_out.get(n, []):
            if edge[e] is None:
                continue
            n1, n2, EC = edge_info(edge[e])
            if n1 is None:
                continue
            d1 = node_depth(node[n1]) if n1 in node else 0.0
            d2 = node_depth(node[n2]) if n2 in node else 0.0
            if d1 >= min_node_depth and d2 >= min_node_depth and EC >= min_edge_depth:
                route_out[n] += 1

    return route_in, route_out


def cull_zero_count_edges(node, edge, edge_in, edge_out, route_in, route_out, protected):
    for n in sorted(node):
        if not (route_in.get(n, 0) and route_out.get(n, 0)):
            continue

        for e in edge_in.get(n, []):
            if edge[e] is None:
                continue
            n1, n2, EC = edge_info(edge[e])
            if n1 is None:
                continue
            if n1 in protected or n2 in protected:
                continue
            if (EC == 0 and
                    route_in.get(n1, 0) and route_out.get(n1, 0) and
                    route_in.get(n2, 0) and route_out.get(n2, 0)):
                print(f"Cull edge {n1} to {n2}", file=sys.stderr)
                print(f"IN: {e} {edge[e]}", file=sys.stderr)
                edge[e] = None

        for e in edge_out.get(n, []):
            if edge[e] is None:
                continue
            n1, n2, EC = edge_info(edge[e])
            if n1 is None:
                continue
            if n1 in protected or n2 in protected:
                continue
            if (EC == 0 and
                    route_in.get(n1, 0) and route_out.get(n1, 0) and
                    route_in.get(n2, 0) and route_out.get(n2, 0)):
                print(f"Cull edge {n1} to {n2}", file=sys.stderr)
                print(f"OUT: {e} {edge[e]}", file=sys.stderr)
                edge[e] = None


def cull_isolated_nodes(node, edge, edge_in, edge_out, route_in, route_out,
                        level, min_node_depth, min_edge_depth, protected):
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
                en1, en2, eEC = edge_info(edge[e_out])
                if en1 is None:
                    continue
                if en1 == n:
                    in_ok = True
                    continue
                d1 = node_depth(node[en1]) if en1 in node else 0.0
                d2 = node_depth(node[en2]) if en2 in node else 0.0
                if d1 >= min_node_depth and d2 >= min_node_depth and eEC >= min_edge_depth:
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
                en1, en2, eEC = edge_info(edge[e_in])
                if en1 is None:
                    continue
                if en2 == n:
                    out_ok = True
                    continue
                d1 = node_depth(node[en1]) if en1 in node else 0.0
                d2 = node_depth(node[en2]) if en2 in node else 0.0
                if d1 >= min_node_depth and d2 >= min_node_depth and eEC >= min_edge_depth:
                    out_ok = True
            if not out_ok:
                all_out_ok = False

        if level > 3:
            pass  # most permissive: always cull
        elif level > 2:
            if not (all_in_ok or all_out_ok):
                continue
        else:  # level == 2
            if not (all_in_ok and all_out_ok):
                continue

        print(f"Cull node {n}", file=sys.stderr)
        for e in edge_in.get(n, []):
            if edge[e] is not None:
                print(f"IN: {e} {edge[e]}", file=sys.stderr)
            edge[e] = None
        for e in edge_out.get(n, []):
            if edge[e] is not None:
                print(f"OUT {e} {edge[e]}", file=sys.stderr)
            edge[e] = None
        node[n] = None


def merge_linear_chains(node, edge, edge_in, edge_out, protected):
    _L_PP = re.compile(r'^L\t\S+\t\+\t\S+\t\+')
    _L_N2 = re.compile(r'^L\t\S+\t[+-]\t(\S+)\t[+-]')

    while True:
        merged = False
        for n1 in sorted(node):
            if node[n1] is None:
                continue
            if n1 in protected:
                continue

            # Find the single active out-edge of n1
            n1_out = 0
            n2 = None
            e_out = None
            for e in edge_out.get(n1, []):
                if edge[e] is not None:
                    e_out = e
                    m = _L_N2.match(edge[e])
                    if m:
                        n2 = m.group(1)
                    n1_out += 1

            if n1_out != 1 or n2 is None or n2 in protected:
                continue

            # Find the single active in-edge of n2
            n2_in = 0
            e_in = None
            for e in edge_in.get(n2, []):
                if edge[e] is not None:
                    e_in = e
                    n2_in += 1

            if n2_in != 1 or e_in != e_out:
                continue

            if not _L_PP.match(edge[e_in]):
                continue

            print(f"Merge {n1} -> {n2}", file=sys.stderr)

            N1 = node[n1].split('\t')
            N2 = node[n2].split('\t')
            N1[2] += N2[2]  # concatenate sequences

            SC_pos = 0
            LN = 0
            KC = 0
            for i in range(3, len(N1)):
                if N1[i].startswith('LN:'):
                    LN = len(N1[2])
                    N1[i] = f"LN:i:{LN}"
                elif N1[i].startswith('KC:'):
                    m1 = re.search(r'KC:i:(\d+)', N1[i])
                    KC = int(m1.group(1)) if m1 else 0
                    for tag in N2[3:]:
                        if tag.startswith('KC:'):
                            m2 = re.search(r'KC:i:(\d+)', tag)
                            if m2:
                                KC += int(m2.group(1))
                    N1[i] = f"KC:i:{KC}"
                elif 'SC:' in N1[i]:
                    SC_pos = i

            if SC_pos and LN > 0:
                N1[SC_pos] = f"SC:f:{KC / LN}"

            node[n1] = '\t'.join(N1)

            edge[e_in] = None
            edge_out[n1] = []

            for e in edge_out.get(n2, []):
                if edge[e] is None:
                    continue
                E = edge[e].split('\t')
                if E[1] == n2:
                    E[1] = n1
                else:
                    E[3] = n1
                edge[e] = '\t'.join(E)
                edge_out[n1].append(e)

            node[n2] = None
            merged = True
            break

        if not merged:
            break


def main():
    level          = snakemake.params.level           # type: ignore[name-defined]
    min_node_depth = snakemake.params.node_depth      # type: ignore[name-defined]
    min_edge_depth = snakemake.params.edge_depth      # type: ignore[name-defined]
    protected      = set(snakemake.params.diagnostic_nodes)  # type: ignore[name-defined]

    print(f"level={level} min_node_depth={min_node_depth} min_edge_depth={min_edge_depth}",
          file=sys.stderr)
    print(f"protected nodes: {sorted(protected)}", file=sys.stderr)

    with open(snakemake.input.gfa, 'r') as f:  # type: ignore[name-defined]
        lines = f.readlines()
    node, edge, edge_in, edge_out = parse_gfa(lines)

    for n in sorted(node):
        print(f"NODE\t{n}", file=sys.stderr)
        for e in edge_in.get(n, []):
            print(f"IN {e}\t{edge[e]}", file=sys.stderr)
        for e in edge_out.get(n, []):
            print(f"OUT {e}\t{edge[e]}", file=sys.stderr)

    route_in, route_out = count_valid_routes(
        node, edge, edge_in, edge_out, min_node_depth, min_edge_depth)

    cull_zero_count_edges(node, edge, edge_in, edge_out, route_in, route_out, protected)

    if level > 1:
        cull_isolated_nodes(node, edge, edge_in, edge_out, route_in, route_out,
                            level, min_node_depth, min_edge_depth, protected)
        merge_linear_chains(node, edge, edge_in, edge_out, protected)

    with open(snakemake.output[0], 'w') as f:  # type: ignore[name-defined]
        f.write("H\tVN:Z:1.0\n")
        for n in sorted(node):
            if node[n] is not None:
                f.write(f'{node[n]}\n')

        for e in edge:
            if e is not None:
                f.write(f'{e}\n')


if __name__ == '__main__':
    main()
