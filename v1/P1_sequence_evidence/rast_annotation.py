#!/usr/bin/env python3
"""
Symbol-aware RAST / theSeed annotation parser.

Unlike ModelSEEDpy's split_annotation (which splits on "; | / | @" and treats every piece as an
equal role), this parser *interprets* the symbol grammar:

  A / B    multifunctional (usually fused)  -> roles A AND B   (both true)
  A @ B    multifunctional, weak specificity -> roles A AND B  (both true; '@' is overloaded)
  A ; B    ambiguous function                -> role A OR B    (one true, uncertain which)
  A => B   role A, subtype B                  -> role A, specialised by B
  A # X    role A + non-propagating comment X
  A ## X   role A + propagating comment X

Output is a structured RastAnnotation: OR of AND-groups, each role carrying its EC/TC and subtype.
NOTE: these rules apply to RAST only. Manual/curator strings do NOT follow them and must be
handled as a flat token set (no symbol interpretation).
"""
from __future__ import annotations
import re
from dataclasses import dataclass, field

_EC = re.compile(r"\(EC[:\s]+([\d.\-]+)\)|\[EC:\s*([\d.\-\s]+?)\]")
_TC = re.compile(r"\(TC[:\s]+([\w.\-]+)\)")
_ECNUM = re.compile(r"\d+\.\d+\.\d+\.[\d\-]+")


def _extract_ec(s: str) -> list[str]:
    out = []
    for m in _EC.finditer(s):
        out += _ECNUM.findall(m.group(1) or m.group(2) or "")
    return out


def _clean(s: str) -> str:
    s = _EC.sub("", s)
    s = _TC.sub("", s)
    return re.sub(r"\s+", " ", s).strip()


@dataclass
class Role:
    function: str            # clean name (EC/TC parens and subtype removed)
    ec: list[str] = field(default_factory=list)
    tc: list[str] = field(default_factory=list)
    subtype: str | None = None   # from "=>"
    relation: str = "single"     # 'and' (asserted with siblings) | 'or' (alternative)


@dataclass
class RastAnnotation:
    raw: str
    relation: str                # 'AND' (all roles true) | 'OR' (one of) | 'SINGLE'
    groups: list[list[Role]]     # OR of AND-groups (len 1 unless OR)
    comment: str | None = None
    comment_propagating: bool = False

    @property
    def roles(self) -> list[Role]:
        return [r for g in self.groups for r in g]

    def ec_set(self) -> set[str]:
        return {e for r in self.roles for e in r.ec}

    def function_names(self) -> list[str]:
        return [r.function for r in self.roles]

    def summary(self) -> str:
        body = f"  [{self.relation}]"
        for g in self.groups:
            body += "\n    (" + " AND ".join(
                f"{r.function}{' EC'+str(r.ec) if r.ec else ''}{' TC'+str(r.tc) if r.tc else ''}"
                f"{' =>'+r.subtype if r.subtype else ''}" for r in g) + ")"
        if self.comment:
            body += f"\n    comment{'(propagating)' if self.comment_propagating else ''}: {self.comment}"
        return body


def parse_rast_annotation(s: str) -> RastAnnotation:
    raw = s
    comment, prop = None, False
    # comments: '##' (propagating) before '#'
    m = re.search(r"\s##\s", s)
    if m:
        s, comment, prop = s[:m.start()], s[m.end():].strip(), True
    else:
        m = re.search(r"\s#\s", s)
        if m:
            s, comment, prop = s[:m.start()], s[m.end():].strip(), False

    or_parts = re.split(r"\s;\s", s)
    is_or = len(or_parts) > 1
    groups, relation = [], None
    for op in or_parts:
        and_parts = re.split(r"\s[/@]\s", op)
        if relation is None:
            relation = "OR" if is_or else ("AND" if len(and_parts) > 1 else "SINGLE")
        rel = "or" if is_or else ("and" if len(and_parts) > 1 else "single")
        roles = []
        for ap in and_parts:
            ap = ap.strip()
            sub = None
            if " => " in ap:
                ap, sub = ap.split(" => ", 1)
                sub = sub.strip()
            roles.append(Role(_clean(ap), _extract_ec(ap),
                              [m2.group(1) for m2 in _TC.finditer(ap)], sub, rel))
        groups.append(roles)
    return RastAnnotation(raw, relation or "SINGLE", groups, comment, prop)


if __name__ == "__main__":
    tests = [
        "Alpha-aminoadipate aminotransferase (EC 2.6.1.39) @ Leucine transaminase (EC 2.6.1.6) @ Valine transaminase",
        "DNA-binding transcriptional regulator, MocR family / aminotransferase domain",
        "Cysteine desulfurase (EC 2.8.1.7) => IscS",
        "3-deoxy-7-phosphoheptulonate synthase / chorismate mutase [EC:2.5.1.54 5.4.99.5]",
        "Ribose ABC transporter, permease protein RbsC (TC 3.A.1.2.1)",
        "Some enzyme (EC 1.1.1.1) ; Other enzyme (EC 1.1.1.2)",
        "Hydrolase A (EC 3.1.1.1) ## propagating note about specificity",
    ]
    for t in tests:
        a = parse_rast_annotation(t)
        print(repr(t))
        print(a.summary())
        print()
