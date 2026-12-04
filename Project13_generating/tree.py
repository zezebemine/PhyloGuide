
from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class Node:

    name: str = ""
    length: float = 0.0
    children: list["Node"] = field(default_factory=list)
    parent: "Node | None" = None
    depth: float = 0.0

    @property
    def is_leaf(self) -> bool:
        return not self.children

    def add(self, child: "Node") -> None:
        child.parent = self
        self.children.append(child)


def parse_newick(text: str) -> Node:
    s = text.strip()
    if s.endswith(";"):
        s = s[:-1]
    pos = 0
    counter = [0]

    def read_token() -> str:
        nonlocal pos
        start = pos
        while pos < len(s) and s[pos] not in ",():;":
            pos += 1
        return s[start:pos].strip()

    def parse_node() -> Node:
        nonlocal pos
        node = Node()
        if pos < len(s) and s[pos] == "(":
            pos += 1
            while True:
                child = parse_node()
                node.add(child)
                if pos < len(s) and s[pos] == ",":
                    pos += 1
                    continue
                if pos < len(s) and s[pos] == ")":
                    pos += 1
                    break
                raise ValueError(f"malformed newick at {pos}: {s[pos:pos + 20]!r}")
        name = read_token()
        if name:
            node.name = name
        if pos < len(s) and s[pos] == ":":
            pos += 1
            raw = read_token()
            node.length = float(raw)
        if not node.name:
            counter[0] += 1
            node.name = f"n{counter[0]}"
        return node

    root = parse_node()
    if pos != len(s):
        raise ValueError(f"trailing characters in newick: {s[pos:]!r}")
    compute_depths(root)
    return root


def compute_depths(root: Node) -> None:
    root.depth = 0.0
    stack = [root]
    while stack:
        node = stack.pop()
        for child in node.children:
            child.depth = node.depth + child.length
            stack.append(child)


def leaves(root: Node) -> list[Node]:
    out, stack = [], [root]
    while stack:
        node = stack.pop()
        if node.is_leaf:
            out.append(node)
        else:
            stack.extend(node.children)
    return sorted(out, key=lambda n: n.name)


def leaf_names(node: Node) -> frozenset[str]:
    return frozenset(leaf.name for leaf in leaves(node))


def find_clade(root: Node, taxa) -> Node | None:
    wanted = frozenset(taxa)
    stack = [root]
    while stack:
        node = stack.pop()
        if leaf_names(node) == wanted:
            return node
        stack.extend(node.children)
    return None


def check_ultrametric(root: Node, tol: float = 1e-9) -> list[tuple[str, float]]:
    depths = [(leaf.name, round(leaf.depth, 12)) for leaf in leaves(root)]
    if not depths:
        raise ValueError("tree has no leaves")
    first = depths[0][1]
    bad = [(name, depth) for name, depth in depths if abs(depth - first) > tol]
    if bad:
        raise ValueError(f"tree is not ultrametric: {depths}")
    return depths


def edge_heights(root: Node) -> dict[str, int]:
    heights: dict[str, int] = {}
    stack: list[tuple[Node, int]] = [(root, 0)]
    while stack:
        node, height = stack.pop()
        if node.is_leaf:
            heights[node.name] = height
        for child in node.children:
            stack.append((child, height + 1))
    return heights


def check_same_generations(root: Node) -> dict[str, int]:
    heights = edge_heights(root)
    if not heights:
        raise ValueError("tree has no leaves")
    distinct = sorted(set(heights.values()))
    if len(distinct) > 1:
        offenders = sorted((name, height) for name, height in heights.items()
                           if height != distinct[0])
        raise ValueError(
            f"tips are at different generations {distinct}: {offenders[:6]}"
            f"{' ...' if len(offenders) > 6 else ''}")
    return heights


def lca_of(root: Node, taxa) -> Node | None:
    wanted = frozenset(taxa)
    if not wanted:
        return None
    node = root
    while True:
        deeper = None
        for child in node.children:
            if wanted <= leaf_names(child):
                deeper = child
                break
        if deeper is None:
            return node
        node = deeper


def scale_lengths(text: str, factor: float) -> str:
    root = parse_newick(text)
    stack = [root]
    while stack:
        node = stack.pop()
        node.length *= factor
        stack.extend(node.children)
    compute_depths(root)
    return to_newick(root)


def to_newick(root: Node) -> str:
    def render(node: Node, top: bool) -> str:
        body = ""
        if node.children:
            body = "(" + ",".join(render(child, False) for child in node.children) + ")"
        label = "" if top else node.name
        if top:
            return f"{body}{node.name};"
        return f"{body}{label}:{node.length:.6g}"

    return render(root, True)
