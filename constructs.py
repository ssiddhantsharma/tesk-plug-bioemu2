"""TESK1/TESK2 autoinhibitory-plug constructs for the BioEmu2 validation.

Sequences transcribed from UniProt Q96S53 (TESK2, 573 aa) and Q15569 (TESK1,
628 aa), retrieved 2026-12-10. Residue numbering below is UniProt numbering.
Every mutated position was checked against the retrieved record before being
written here; `verify()` re-checks the plug motifs and mutation sites offline.

Construct = natural contiguous span (core + real linker + plug). No GGS chimera:
the real linker keeps the ColabFold alignment clean and avoids a short tether
biasing the plug toward the closed state.
"""

from dataclasses import dataclass, field

# UniProt Q96S53 residues 49-420
TESK2_49_420 = (
    "AFSRLTRLDDFTCEKIGSGFFSEVFKVRHRASGQVMALKMNTLSSNRANMLKEVQLMNRLSHPNILRFMGVCVHQ"
    "GQLHALTEYINSGNLEQLLDSNLHLPWTVRVKLAYDIAVGLSYLHFKGIFHRDLTSKNCLIKRDENGYSAVVADF"
    "GLAEKIPDVSMGSEKLAVVGSPFWMAPEVLRDEPYNEKADVFSYGIILCEIIARIQADPDYLPRTENFGLDYDAF"
    "QHMVGDCPPDFLQLTFNCCNMDPKLRPSFVEIGKTLEEILSRLQEEEQERDRKLQPTARGLLEKAPGVKRLSSLD"
    "DKIPHKSPCPRRTIWLSRSQSDIFSRKPPRTVSVLDPYYRPRDGAARTPKVNPFSARQDLMGGKIKFFDLPS"
)

# UniProt Q15569 residues 54-399
TESK1_54_399 = (
    "VDDFHCAEKIGAGFFSEVYKVRHRQSGQVMVLKMNKLPSNRGNTLREVQLMNRLRHPNILRFMGVCVHQGQLHAL"
    "TEYMNGGTLEQLLSSPEPLSWPVRLHLALDIARGLRYLHSKGVFHRDLTSKNCLVRREDRGFTAVVGDFGLAEKI"
    "PVYREGARKEPLAVVGSPYWMAPEVLRGELYDEKADVFAFGIVLCELIARVPADPDYLPRTEDFGLDVPAFRTLV"
    "GDDCPLPFLLLAIHCCNLEPSTRAPFTEITQHLEWILEQLPEPAPLTRTALTHNQGSVARGGPSATLPRPDPRLS"
    "RSRSDLFLPPSPESPPNWGDNLTRVNPFSLREDLRGGKIKLLDTPS"
)


@dataclass(frozen=True)
class Construct:
    name: str
    uniprot: str
    parent: str
    first_resid: int          # UniProt number of construct position 1
    kinase_domain: tuple      # UniProt, inclusive
    activation_loop: tuple    # UniProt, inclusive; excluded from the core fit
    plug: tuple               # UniProt, inclusive
    plug_motif: str
    anchors: tuple            # (plug_resid, core_resid) pairs, UniProt
    afdb_api: str
    mutations: dict = field(default_factory=dict)   # UniProt resid -> new AA

    def sequence(self) -> str:
        s = list(self.parent)
        for resid, aa in self.mutations.items():
            s[resid - self.first_resid] = aa
        return "".join(s)

    def idx(self, resid: int) -> int:
        """UniProt residue number -> 0-based index into the construct."""
        i = resid - self.first_resid
        if not 0 <= i < len(self.parent):
            raise ValueError(f"{self.name}: residue {resid} outside construct")
        return i

    def core_indices(self) -> list:
        lo, hi = self.kinase_domain
        alo, ahi = self.activation_loop
        return [self.idx(r) for r in range(lo, hi + 1) if not alo <= r <= ahi]

    def plug_indices(self) -> list:
        lo, hi = self.plug
        return [self.idx(r) for r in range(lo, hi + 1)]


TESK2 = Construct(
    name="T2_WT",
    uniprot="Q96S53",
    parent=TESK2_49_420,
    first_resid=49,
    kinase_domain=(58, 313),
    activation_loop=(188, 218),
    plug=(399, 417),
    plug_motif="VNPFSARQDLMGGKIKFFD",
    anchors=((400, 258), (402, 220), (405, 228), (414, 176)),
    afdb_api="https://alphafold.ebi.ac.uk/api/prediction/Q96S53",
)

TESK1 = Construct(
    name="T1_WT",
    uniprot="Q15569",
    parent=TESK1_54_399,
    first_resid=54,
    kinase_domain=(57, 314),
    activation_loop=(189, 219),
    plug=(378, 396),
    plug_motif="VNPFSLREDLRGGKIKLLD",
    anchors=((379, 259), (381, 221), (384, 229), (396, 179)),
    afdb_api="https://alphafold.ebi.ac.uk/api/prediction/Q15569",
)


def _mutant(base: Construct, name: str, muts: dict) -> Construct:
    return Construct(**{**base.__dict__, "name": name, "mutations": muts})


# The four TESK2 variants with published MD numbers, plus the TESK1 pair.
# Published plug_bound_lt4A_pct (n=3 x 250 ns, two-chain untethered MD):
#   T2_A404V 99.6 | T2_WT 92.9 | T2_F402A 68.8 | T2_NFR_AAA 11.5
#   T1_R384W 17.3 | T1_WT 0.8
VARIANTS = {
    "T2_WT": TESK2,
    "T2_A404V": _mutant(TESK2, "T2_A404V", {404: "V"}),
    "T2_F402A": _mutant(TESK2, "T2_F402A", {402: "A"}),
    "T2_N400A": _mutant(TESK2, "T2_N400A", {400: "A"}),
    "T2_R405A": _mutant(TESK2, "T2_R405A", {405: "A"}),
    "T2_NFR_AAA": _mutant(TESK2, "T2_NFR_AAA", {400: "A", 402: "A", 405: "A"}),
    "T1_WT": TESK1,
    "T1_R384W": _mutant(TESK1, "T1_R384W", {384: "W"}),
}

# None = the preprint never simulated this variant; these are new predictions.
PUBLISHED_BOUND_PCT = {
    "T2_A404V": 99.6, "T2_WT": 92.9, "T2_F402A": 68.8,
    "T2_NFR_AAA": 11.5, "T1_R384W": 17.3, "T1_WT": 0.8,
    "T2_N400A": None, "T2_R405A": None,
}

# Wild-type identity at every position this study touches.
_EXPECTED_WT = {
    "Q96S53": {400: "N", 402: "F", 404: "A", 405: "R", 414: "K",
               258: "D", 220: "P", 228: "L", 176: "D"},
    "Q15569": {379: "N", 381: "F", 384: "R", 396: "D",
               259: "D", 221: "P", 229: "L", 179: "K"},
}


def verify() -> None:
    """Offline self-check. Raises on any numbering drift."""
    for base in (TESK2, TESK1):
        plug = "".join(base.parent[i] for i in base.plug_indices())
        assert plug == base.plug_motif, f"{base.uniprot} plug {plug} != {base.plug_motif}"
        for resid, aa in _EXPECTED_WT[base.uniprot].items():
            got = base.parent[base.idx(resid)]
            assert got == aa, f"{base.uniprot} {resid}: expected {aa}, construct has {got}"
    for name, v in VARIANTS.items():
        seq = v.sequence()
        assert len(seq) == len(v.parent), f"{name}: length changed"
        n_diff = sum(a != b for a, b in zip(seq, v.parent, strict=True))
        assert n_diff == len(v.mutations), f"{name}: {n_diff} diffs, {len(v.mutations)} mutations"
        for resid, aa in v.mutations.items():
            assert seq[v.idx(resid)] == aa, f"{name}: {resid} not mutated to {aa}"


if __name__ == "__main__":
    verify()
    for name, v in VARIANTS.items():
        print(f"{name:12s} {v.uniprot} len={len(v.sequence())} "
              f"muts={v.mutations or '-'} published={PUBLISHED_BOUND_PCT[name]}%")
    print("\nverify() passed")
