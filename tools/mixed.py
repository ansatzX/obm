"""Regenerate the pure-C mixed jet of the lower, fixed-density map.

Requires pycparser and a C preprocessor only for regeneration. Inputs and
temporaries become jets, parameter tables stay real. No SCF iteration is taped.
"""

import re
import subprocess
from pathlib import Path

from pycparser import c_ast as A
from pycparser import c_generator, c_parser

root = Path(__file__).resolve().parents[1]


def lower(name):
    return (root / "src/lower" / name).read_text()


gx = lower("gx.h")
src = "typedef unsigned long size_t;typedef int El;typedef int Sh;typedef int Parameters;\n"
src += lower("parameters.h").split("extern _Thread_local")[1].split(";", 1)[1]
src += (
    "\n"
    + gx[gx.index("#define PI") : gx.index("typedef struct")]
    + gx[gx.index("static inline double dist") : gx.index("int basis(")]
)
src += "typedef struct {double *a,*b,*ps,*sps,*q,*es,*atom,*gk,*work;int *first,*row,*col;} Response;static Response *capture;static const double *aes_kernel;\n"
for name in ("eeq", "int2", "el2", "ex2", "dcache"):
    s = lower(name + ".c").split('#include "response_kernel.h"')[0]
    s = re.sub(r"if\(grad\)\{fail=charge_pull.*", "", s)
    # A zero primal multiplier can still carry a nonzero tangent.
    # Contracted primitive coefficients depend on qeff. At a zero crossing
    # their value vanishes but their first and mixed derivatives need not.
    if name == "int2":
        for var in ("ca", "cb"):
            guard = f" || {var} == 0.0"
            if s.count(guard) != 1:
                raise ValueError(f"unexpected primitive guard for {var}")
            s = s.replace(guard, "")
    s = re.sub(r"if\s*\((f|v\[mu\]|v\[nu\]) == 0.0\)\s*continue;", "", s)
    s = s.replace(
        "if(!grad)memset(g->cn", "(void)bco;(void)bcn;(void)bq;if(!grad)memset(g->cn"
    )
    s = s.replace(
        "memcpy(p,pol[a][best],23*sizeof(double))",
        "for(int l=0;l<23;l++)p[l]=pol[a][best][l]",
    )
    s = s.replace(
        "mmul(n,0,0,a,b,c,0);",
        "for(int i=0;i<n;i++)for(int k=0;k<n;k++){double v=0;for(int j=0;j<n;j++)v+=a[i*n+j]*b[j*n+k];c[i*n+k]=v;}",
    )
    src += s + "\n"
s = lower("scf.c")
src += (
    s[
        s.index("typedef struct {", s.index("#define GX_SQRT_TINY")) : s.index(
            "/* The overlap factor"
        )
    ]
    + s[s.index("double gx_fixed(") : s.index("extern void gx_excache")]
)
src = re.sub(r"^#include.*", "", src, flags=re.MULTILINE)
src = re.sub(
    r"\b(G|dist|electro|aes|exchange|basis_pair|basis|integrals|disp|gx_fixed|gx_excache|gx_aescache|dcache|d4parts)\b",
    r"jet_\1",
    src,
)
src = re.sub(r"\bja\b", "atom_j", src)
src = subprocess.check_output(["cc", "-E", "-P", "-x", "c", "-"], input=src, text=True)
ast = c_parser.CParser().parse(src)
ops = {"+": "ja", "-": "js", "*": "jm", "/": "jd"}


class Gen(c_generator.CGenerator):
    def __init__(self):
        super().__init__()
        self.ids = {}
        self.fields = {}
        self.fns = {}

    def typ(self, n):
        if isinstance(n, A.TypeDecl):
            return self.typ(n.type)
        if isinstance(n, A.IdentifierType):
            return "J" if n.names == ["double"] else n.names[0]
        if isinstance(n, (A.ArrayDecl, A.PtrDecl)):
            return self.typ(n.type) + "*"
        if isinstance(n, A.ID):
            return self.ids.get(n.name, "")
        if isinstance(n, A.ArrayRef):
            return self.typ(n.name)[:-1]
        if isinstance(n, A.StructRef):
            return self.fields.get((self.typ(n.name).rstrip("*"), n.field.name), "")
        if isinstance(n, A.FuncCall):
            return self.fns.get(n.name.name, ("", []))[0]
        if isinstance(n, A.UnaryOp):
            t = self.typ(n.expr)
            if n.op == "*":
                return t[:-1]
            if n.op == "&":
                return t + "*"
            if n.op in ("!", "sizeof"):
                return ""
            return t
        if isinstance(n, A.Cast):
            return self.typ(n.to_type.type)
        if isinstance(n, A.BinaryOp) and n.op in ops:
            a, b = self.typ(n.left), self.typ(n.right)
            if a.endswith("*") or b.endswith("*"):
                return a or b
            if "J" in (a, b):
                return "J"
        if isinstance(n, A.Assignment):
            return self.typ(n.lvalue)
        if isinstance(n, A.TernaryOp):
            a, b = self.typ(n.iftrue), self.typ(n.iffalse)
            return "J" if "J" in (a, b) else a or b
        return ""

    def visit_IdentifierType(self, n):
        return self.typ(n) if self.typ(n) == "J" else super().visit_IdentifierType(n)

    def visit_Typedef(self, n):
        if isinstance(n.type.type, A.Struct):
            for d in n.type.type.decls:
                self.fields[n.name, d.name] = self.typ(d.type)
        return super().visit_Typedef(n)

    def visit_FuncDef(self, n):
        old = self.ids.copy()
        t = n.decl.type
        self.ret = self.typ(t.type)
        self.fns[n.decl.name] = (self.ret, [self.typ(d.type) for d in t.args.params])
        s = super().visit_FuncDef(n)
        self.ids = old
        return "static " + s if "static" not in n.decl.storage else s

    def visit_Compound(self, n):
        old = self.ids.copy()
        s = super().visit_Compound(n)
        self.ids = old
        return s

    def visit_Decl(self, n, no_type=False):
        t = self.typ(n.type)
        if n.name:
            self.ids[n.name] = t
        if (
            n.init
            and t.rstrip("*") == "J"
            and (t == "J" or isinstance(n.init, A.InitList))
        ):

            def init(v):
                if isinstance(v, A.InitList):
                    return "{" + ",".join(map(init, v.exprs)) + "}"
                return self.j(v)

            val = init(n.init)
            if "static" in n.storage:
                val = re.sub(r"jc\(([^()]+)\)", r"{\1,0,0,0}", val)
            n.init = None
            return super().visit_Decl(n, no_type) + " = " + val
        return super().visit_Decl(n, no_type)

    def j(self, n):
        return self.visit(n) if self.typ(n) == "J" else "jc(" + self.visit(n) + ")"

    def v(self, n):
        return "(" + self.visit(n) + ").v" if self.typ(n) == "J" else self.visit(n)

    def visit_CompoundLiteral(self, n):
        if self.typ(n.type.type) == "SphTerm":
            x = n.init.exprs
            return (
                "(SphTerm){"
                + ",".join(self.visit(i) for i in x[:3])
                + ","
                + self.j(x[3])
                + "}"
            )
        return super().visit_CompoundLiteral(n)

    def visit_BinaryOp(self, n):
        if "J" not in (self.typ(n.left), self.typ(n.right)):
            return super().visit_BinaryOp(n)
        if n.op in ops:
            return ops[n.op] + "(" + self.j(n.left) + "," + self.j(n.right) + ")"
        return "((" + self.v(n.left) + ")" + n.op + "(" + self.v(n.right) + "))"

    def visit_Assignment(self, n):
        if self.typ(n.lvalue) != "J":
            return super().visit_Assignment(n)
        a, b = self.visit(n.lvalue), self.j(n.rvalue)
        if n.op != "=":
            assert "++" not in a
            b = ops[n.op[0]] + "(" + a + "," + b + ")"
        return a + " = " + b

    def visit_UnaryOp(self, n):
        if self.typ(n.expr) == "J":
            if n.op == "-":
                return "js(jc(0)," + self.visit(n.expr) + ")"
            if n.op == "!":
                # The ATM product is skipped only for a zero in every lane.
                if not isinstance(n.expr, A.ID) or n.expr.name != "m":
                    raise ValueError("review new jet zero test")
                return "jzero(m)"
        return super().visit_UnaryOp(n)

    def visit_Cast(self, n):
        if self.typ(n) == "J":
            return self.j(n.expr)
        return super().visit_Cast(n)

    def visit_TernaryOp(self, n):
        f = self.j if self.typ(n) == "J" else self.visit
        return "((" + self.v(n.cond) + ")?(" + f(n.iftrue) + "):(" + f(n.iffalse) + "))"

    def visit_Return(self, n):
        if self.ret == "J":
            return "return " + self.j(n.expr) + ";"
        return super().visit_Return(n)

    def visit_FuncCall(self, n):
        name = n.name.name
        if name == "isfinite":
            return "isfinite(" + self.v(n.args.exprs[0]) + ")"
        if name not in self.fns:
            return super().visit_FuncCall(n)
        ts = self.fns[name][1]
        return (
            name
            + "("
            + ",".join(
                self.j(a) if t == "J" else self.visit(a)
                for a, t in zip(n.args.exprs, ts, strict=True)
            )
            + ")"
        )


g = Gen()
for f in ("pow", "sqrt", "erf", "fabs", "tanh", "exp"):
    g.fns[f] = ("J", ["J"] * (2 if f == "pow" else 1))
code = (
    "// SPDX-License-Identifier: LGPL-3.0-or-later\n// Generated by tools/mixed.py.\n"
)
for node in ast.ext[4:]:
    # A cache from another coordinate pair would have different tangents.
    if isinstance(node, A.FuncDef) and node.decl.name in (
        "jet_gx_excache", "jet_gx_aescache", "jet_dcache"
    ):
        continue
    code += g.visit(node) + ("\n" if isinstance(node, A.FuncDef) else ";\n")
code = re.sub(r"\b(pow|sqrt|erf|fabs|tanh|exp)\(", r"j\1(", code)
(root / "src/hessian/fixed.inc").write_text(
    subprocess.check_output(["clang-format"], input=code, text=True)
)
