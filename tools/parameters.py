"""Emit the immutable C defaults and the runtime loader's field index."""
import math
import sys
import tomllib
from pathlib import Path

SYMBOLS = """H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe
Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe
Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb
Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr""".split()

GROUPS = {
    "obm": "ax etemp etemp_retry s1c_scale gamma_scale",
    "hamiltonian.xtb": "cn_exp basis_cn_exp cn_cutoff aniso_exp aniso_en",
    "hamiltonian.xtb.shell": "kss kpp kdd kff kdf",
    "charge.eeqbc": "kcn norm_exp en_norm kbc kcnrad",
    "electrostatics": "split_slope split_offset hubbard_exp k3_texp k3_onsite k3_offsite ksh3 ksh4 k4_fallback",
    "exchange": "frscale omega lrscale hubbard_exp hubbard_exp_r0 gexp ondiag frscale_onsite offdiag kq",
    "repulsion": "kexp k2 k2light k3 k4 alpha_short kexp_short k_s cutoff",
    "aes": "aes_kdmp aes_kexp",
    "dispersion.d4": "s6 s9 a1 a2 steepness cn_exp cn_cutoff cutoff atm_cutoff",
}
TABLES = """eeqbc_chi eeqbc_eta eeqbc_rad eeqbc_kcnchi eeqbc_kqchi eeqbc_cap
eeqbc_cov_radii eeqbc_avg_cn eeqbc_rvdw_scale pauling_en rcov_basis_cn onecx spin_w0""".split()
ATOM = """ns na al ae av k1 k2 k3 kq k1_h0_scale kq_h0_scale k2_h0_scale k3_h0_scale
h0_rad h0_aniso_scale h0_diat_scale_sig h0_diat_scale_pi h0_diat_scale_del zeff arep gam
gam_cn gam3 gam4 cscale crad en increment cn_rcov rvdw_scale rep_cn rep_q rep_roffset
rep_k1 ipea_cn aes_dip_scale wll_scale""".split()
SHELL = """l ng exp co env level kcn shpoly2 shpoly4 h0_exp_scale refocc zeffsh
ipea lgam lgam_fx avg_exp_fx""".split()
POSITIVE = set("""etemp etemp_retry s1c_scale gamma_scale obm_gam obm_s1c_scale gam
exp cn_exp basis_cn_exp cn_cutoff kcnrad en_norm gexp ondiag offdiag cutoff atm_cutoff
eeqbc_rad eeqbc_avg_cn eeqbc_cov_radii rcov_basis_cn h0_exp_scale
cn_rcov arep h0_rad rvdw_scale crad eeqbc_rvdw_scale eeqbc_cap zeff lgam lgam_fx
avg_exp_fx kexp kexp_short aniso_exp aes_kexp""".split())

def generate(source, dest):
    doc = tomllib.loads(source.read_text())
    if doc.pop("meta") != dict(name="OBM1", version=1, format=1):
        raise ValueError("unsupported parameter metadata")
    fields = {}
    initial = []
    obm = doc["obm"]
    index = ('canonical', 'mokit').index(obm.pop("active_selector", "canonical"))
    initial.append(f".obm_selector = {index},")
    index = ('auto', 'dense', 'davidson').index(obm.pop("ci_solver", "auto"))
    initial.append(f".obm_ci_solver = {index},")
    index = ('full', 'srobm').index(obm.pop("two_body", "srobm"))
    initial.append(f".obm_two_body = {index},")
    sections = {"meta"}

    def add(section, table, key, path, size=0, optional=False):
        full = section + "." + key
        sections.add(section)
        value = table.pop(key, None) if optional else table.pop(key)
        fixed = key in ("l", "ng", "al", "ns", "na")
        kind = "FIXED" if fixed else "POSITIVE" if key in POSITIVE else "REAL"
        if key in ("ax", "omega", "frscale", "lrscale", "s6", "refocc", "frscale_onsite"):
            kind = "UNIT" if key == "ax" else "NONNEGATIVE"
        if key in ("en", "wll_scale", "spin_w0"):
            kind = "RESERVED"
        fields[full] = f'{{"{full}", offsetof(Parameters, {path}), {size}, {kind}}},'
        if optional and value is None:
            return
        items = value if size else [value]
        if not isinstance(items, list) or len(items) != (size or 1):
            raise ValueError(full)
        for x in items:
            if type(x) not in (int, float) or not math.isfinite(x):
                raise ValueError(full)
            if fixed and type(x) is not int:
                raise ValueError(full)
            if kind == "POSITIVE" and x <= 0 or kind == "UNIT" and not 0 <= x <= 1 or kind == "NONNEGATIVE" and x < 0:
                raise ValueError(full)
        data = ", ".join(map(str, items))
        if size:
            data = "{" + data + "}"
        initial.append(f".{path} = {data},")

    for group, keys in GROUPS.items():
        table = doc
        for part in group.split("."):
            table = table[part]
        for key in keys.split():
            n = 4 if key in ("offdiag","kq","ksh3","ksh4","aes_kdmp","aes_kexp") else 0
            add(group, table, key, group.replace(".", "_") + "_" + key, n)
    elements = doc.pop("element")
    for z, symbol in enumerate(SYMBOLS, 1):
        section = "element." + symbol
        a = elements.pop(symbol)
        shells = a.pop("shells")
        if not 1 <= a["ns"] == len(shells) <= 4 or not 0 <= a["na"] <= 4:
            raise ValueError(section)
        for key in ATOM:
            add(section, a, key, f"atoms[{z}].{key}", 4 if key in ("al","ae","av") else 0)
        for key in TABLES:
            add(section, a, key, f"{key}[{z-1}]", 10 if key in ("onecx","spin_w0") else 0)
        for key in ("obm_gam","obm_s1c_scale"):
            add(section, a, key, f"atom_{key}[{z}]", optional=True)
        if a:
            raise ValueError((section, a.keys()))
        for i, (name, sh) in enumerate(sorted(shells.items())):
            ng = sh["ng"]
            if not 1 <= ng <= 9 or not 0 <= sh["l"] <= 3 or name != str(i+1)+"spdf"[sh["l"]]:
                raise ValueError((section, name))
            for key in SHELL:
                add(section+".shells."+name, sh, key, f"atoms[{z}].sh[{i}].{key}",
                    ng if key in ("exp","co","env") else 0)
            if sh:
                raise ValueError((section, sh.keys()))
    def empty(t):
        return isinstance(t,dict) and all(empty(v) for v in t.values())
    if elements or not empty(doc):
        raise ValueError("unexpected parameter groups or keys")
    lines = ["static const Parameters defaults = {", *initial, "};",
             "static const Field fields[] = {", *[fields[k] for k in sorted(fields)], "};",
             "static const char *const sections[] = {", *[f'"{k}",' for k in sorted(sections)], "};"]
    dest.write_text("\n".join(lines)+"\n")

if __name__ == "__main__":
    generate(Path(sys.argv[1]), Path(sys.argv[2]))
