"""Private TREM2 series. Residue numbers follow the installed A_01 parent."""
from functools import lru_cache
from itertools import combinations
from math import comb

from rdkit import Chem
from source.candidates import CONTROL, RES, RING_SS, append_atom, atom_lookup, reconstruct, set_microstate

# position, operation, existing side-chain atom, appended atom, new PDB residue name
SUBSTITUTIONS = {
    "DTrp4": (4, "invert_alpha", "", "", "DTR"),
    "LAbu5": (5, "extend", "CB", "CG", "ABU"),
    "DGln6": (6, "invert_alpha", "", "", "DGN"),
    "LNva10": (10, "extend", "CG", "CD", "NVA"),
}
REFERENCE = {0: CONTROL, 1 << 3: "T12-NMe-Ala5", 1 << 5: "T12-NMe-Asn7", 1 << 8: "T12-NMe-Abu10"}
NATIVE = "native"
SECOND_CONTROL = "TREM2-6"


def methyl_sites(mask):
    return tuple(i for i in range(2, 12) if mask & (1 << (i - 2)))


def shift_for_sites(sites):
    return sum(1 << (i - 2) for i in sites)


def substitutions(scaffold):
    return [] if scaffold == NATIVE else scaffold.split("+")


@lru_cache(maxsize=16)
def scaffold_graph(scaffold):
    base = Chem.RWMol(reconstruct(CONTROL, 0))
    ix = atom_lookup(base)
    expected_tags = {a.GetIdx(): a.GetChiralTag() for a in base.GetAtoms()
                     if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
    for name in substitutions(scaffold):
        pos, op, start, end, resname = SUBSTITUTIONS[name]
        for atom in base.GetAtoms():
            info = atom.GetPDBResidueInfo()
            if info.GetResidueNumber() == pos:
                info.SetResidueName(resname)
        if op == "invert_alpha":
            alpha = base.GetAtomWithIdx(ix[pos, "CA"])
            if alpha.GetChiralTag() not in (Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW):
                raise ValueError(f"Undefined alpha stereochemistry at {pos}")
            expected_tags[alpha.GetIdx()] = (Chem.ChiralType.CHI_TETRAHEDRAL_CW
                                             if alpha.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                                             else Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
            alpha.InvertChirality()
        elif op == "extend":
            append_atom(base, ix[pos, start], pos, end, resname)
    Chem.SanitizeMol(base)
    Chem.AssignStereochemistry(base, cleanIt=True, force=True)
    tags = {a.GetIdx(): a.GetChiralTag() for a in base.GetAtoms()
            if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
    if tags != expected_tags or len(base.GetSubstructMatches(RING_SS)) != 1:
        raise ValueError(f"Unexpected stereochemistry or disulfide for {scaffold}")
    return Chem.Mol(base)


def eligible_positions(parent):
    ix = atom_lookup(parent)
    result = []
    for pos in range(2, len(RES[CONTROL]) + 1):
        atom = parent.GetAtomWithIdx(ix[pos, "N"])
        neighbours = {a.GetIdx() for a in atom.GetNeighbors()}
        if neighbours == {ix[pos - 1, "C"], ix[pos, "CA"]} and atom.GetTotalNumHs() == 1 and atom.GetFormalCharge() == 0:
            result.append(pos)
    return result


def make_structure(scaffold, mask, ion=False):
    if scaffold == SECOND_CONTROL:
        if mask:
            raise ValueError("The TREM2-6 reference has no edits")
        mol = reconstruct(SECOND_CONTROL, 0)
        return set_microstate(SECOND_CONTROL, mol) if ion else mol
    parent = scaffold_graph(scaffold)
    mol = Chem.RWMol(parent)
    ix = atom_lookup(parent)
    for pos in methyl_sites(mask):
        nitrogen = mol.GetAtomWithIdx(ix[pos, "N"])
        if nitrogen.GetTotalNumHs() != 1:
            raise ValueError(f"Ineligible backbone NH at position {pos}")
        append_atom(mol, nitrogen.GetIdx(), pos, "CME", nitrogen.GetPDBResidueInfo().GetResidueName())
    Chem.SanitizeMol(mol)
    if not mol.HasSubstructMatch(RING_SS) or mol.GetNumHeavyAtoms() != parent.GetNumHeavyAtoms() + mask.bit_count():
        raise ValueError("Unexpected ring or heavy atom count")
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return set_microstate(CONTROL, mol) if ion else Chem.Mol(mol)


def design_space():
    opts = tuple(SUBSTITUTIONS)
    for nsub, max_methyl in [(0, 10), (1, 2), (2, 1)]:
        for subs in combinations(opts, nsub):
            scaffold = "+".join(subs) or NATIVE
            sites = eligible_positions(scaffold_graph(scaffold))
            if sites != list(range(2, 12)):
                raise ValueError(f"Unexpected parent backbone chemistry on {scaffold}: {sites}")
            for k in range(max_methyl + 1):
                for selected in combinations(sites, k):
                    yield scaffold, shift_for_sites(selected)


def space_size():
    return 2**10 + len(SUBSTITUTIONS) * (1 + 10 + comb(10, 2)) + comb(len(SUBSTITUTIONS), 2) * 11


def design_label(scaffold, mask):
    if scaffold == SECOND_CONTROL:
        return SECOND_CONTROL
    if scaffold == NATIVE and mask in REFERENCE:
        return REFERENCE[mask]
    return f"{scaffold}_{mask:03x}"


def native_trypsin_contexts(scaffold, mask):
    # Two native basic P1 residues. Report backbone chemistry, not cleavage rates.
    left = []
    altered = []
    for p1 in [2, 3]:
        changes = []
        if p1 + 1 in methyl_sites(mask):
            changes.append("NMe-P1prime")
        if p1 + 1 == 4 and "DTrp4" in substitutions(scaffold):
            changes.append("D-P1prime")
        if changes:
            altered.append(f"{p1}-{p1+1}:" + "+".join(changes))
        else:
            left.append(f"{p1}-{p1+1}")
    return len(left), "|".join(altered)
