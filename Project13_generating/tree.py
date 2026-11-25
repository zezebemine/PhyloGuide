"""Hand-written Newick trees: parse, depths, clades, ultrametric check.

The tree is an *input* (what a real user would hand over), never inferred or
randomly generated here.

中文说明：
手写 Newick 树的解析与校验：深度、clade、等深、"代数相同"。
树是**输入**（真实使用者会直接给一棵树），这里既不推断也不随机生成。
本模型对"当代物种同代"的定义是**结构性**的：所有末端到根的**分叉层数相同**，
且每一层携带相同的突变预算。所以除了"等深"（枝长和相同），还要检查"代数相同"。
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class Node:
    """树的一个节点。"""

    name: str = ""                     # 节点名（叶节点是物种名；内部节点通常是 clade 名）
    length: float = 0.0                # 与父节点之间的枝长（= 突变预算，不是估计值）
    children: list["Node"] = field(default_factory=list)
    parent: "Node | None" = None
    depth: float = 0.0                 # 到根的累计枝长，由 compute_depths 填

    @property
    def is_leaf(self) -> bool:
        """没有子节点就是末端物种。"""
        return not self.children

    def add(self, child: "Node") -> None:
        """挂上一个子节点，同时记下父指针。"""
        child.parent = self
        self.children.append(child)


def parse_newick(text: str) -> Node:
    """解析 Newick 文本，返回根节点（未命名的内部节点会得到 n1、n2…… 的占位名）。

    支持的形式：`(a:0.1,b:0.1)clade:0.2`、多叉、结尾分号可有可无。
    解析完立刻算好每个节点的深度，方便后面做等深/代数检查。
    """
    s = text.strip()
    if s.endswith(";"):
        s = s[:-1]
    pos = 0
    counter = [0]

    def read_token() -> str:
        """读一段连续字符（名字或枝长），遇到结构符号就停。"""
        nonlocal pos
        start = pos
        while pos < len(s) and s[pos] not in ",():;":
            pos += 1
        return s[start:pos].strip()

    def parse_node() -> Node:
        nonlocal pos
        node = Node()
        # 以 "(" 开头说明这是一个内部节点，递归解析它的孩子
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
        # 节点的名字（叶节点即物种名）
        name = read_token()
        if name:
            node.name = name
        # 可选的枝长
        if pos < len(s) and s[pos] == ":":
            pos += 1
            raw = read_token()
            node.length = float(raw)
        # 内部节点没写名字时补一个占位名，保证后续按名字查找不出错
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
    """广度/深度遍历一次，把"到根的累计枝长"写进每个节点的 depth。"""
    root.depth = 0.0
    stack = [root]
    while stack:
        node = stack.pop()
        for child in node.children:
            child.depth = node.depth + child.length
            stack.append(child)


def leaves(root: Node) -> list[Node]:
    """所有末端节点，按名字排序（保证输出稳定）。"""
    out, stack = [], [root]
    while stack:
        node = stack.pop()
        if node.is_leaf:
            out.append(node)
        else:
            stack.extend(node.children)
    return sorted(out, key=lambda n: n.name)


def leaf_names(node: Node) -> frozenset[str]:
    """某个节点下面所有物种名的集合（用来判断"是不是同一个 clade"）。"""
    return frozenset(leaf.name for leaf in leaves(node))


def find_clade(root: Node, taxa) -> Node | None:
    """Return the node whose leaf set equals *taxa* exactly, else None.

    中文说明：找出叶子集合恰好等于 `taxa` 的节点；找不到返回 None。
    scope 必须对应这样的节点（"wanted 的物种在树上是一支"），
    否则"按系统发育分区打分"就无从谈起。
    """
    wanted = frozenset(taxa)
    stack = [root]
    while stack:
        node = stack.pop()
        if leaf_names(node) == wanted:
            return node
        stack.extend(node.children)
    return None


def check_ultrametric(root: Node, tol: float = 1e-9) -> list[tuple[str, float]]:
    """检查所有末端到根的枝长和相同（等深）；不一致就报错。"""
    depths = [(leaf.name, round(leaf.depth, 12)) for leaf in leaves(root)]
    if not depths:
        raise ValueError("tree has no leaves")
    first = depths[0][1]
    bad = [(name, depth) for name, depth in depths if abs(depth - first) > tol]
    if bad:
        raise ValueError(f"tree is not ultrametric: {depths}")
    return depths


def edge_heights(root: Node) -> dict[str, int]:
    """Number of edges (= generations) from the root down to each leaf.

    中文说明：每个末端到根经过多少条边（= 多少代）。
    """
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
    """Every extant species must sit the same number of generations below the root.

    This is the model's definition of "contemporary species": all tips are extant
    and all have the same number of branching steps, each carrying the same
    mutation budget.  Equal total branch length alone is *not* enough - it would
    accept a tree where one lineage splits three times and another twice.

    中文说明：检查所有末端的分叉层数相同（= 代数相同）；不一致就报错。
    这是本模型对"当代物种同代"的定义：所有末端都是现存物种，且分叉次数相同、
    每一代携带相同的突变预算。**仅"枝长和相同"是不够的**——它会把
    "一个谱系分叉 3 次、另一个只分叉 2 次"的树也放过。
    """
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
    """Deepest node whose leaf set contains every taxon in *taxa*.

    中文说明：一组物种的"最近共同祖先"节点（最深的、叶子集合包含这组物种的节点）。
    """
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
    """Multiply every branch length by *factor* (keeps the tree ultrametric).

    中文说明：把所有枝长乘上一个倍数（扫描分歧度时用），等深性质保持不变。
    """
    root = parse_newick(text)
    stack = [root]
    while stack:
        node = stack.pop()
        node.length *= factor
        stack.extend(node.children)
    compute_depths(root)
    return to_newick(root)


def to_newick(root: Node) -> str:
    """把树写回 Newick 文本。

    出口处单独处理根节点：根不写名字后缀冒号与枝长（写成 `...root;`），
    子节点统一写 `名字:枝长`。这样避免用字符串裁剪导致"名字以 0 结尾被吃掉"。
    """
    def render(node: Node, top: bool) -> str:
        body = ""
        if node.children:
            body = "(" + ",".join(render(child, False) for child in node.children) + ")"
        label = "" if top else node.name
        if top:
            return f"{body}{node.name};"
        return f"{body}{label}:{node.length:.6g}"

    return render(root, True)
