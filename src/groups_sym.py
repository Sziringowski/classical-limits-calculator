from itertools import permutations
from typing import Literal


class SymmetryGroup:
    def __init__(
        self,
        arity: int,
        symmetry_type: Literal["S_n", "S_n x S_n", "S_n x S_n x Z_m"],
    ):
        self.arity = arity
        self.symmetry_type = symmetry_type
        self.letters = []
        match self.arity:
            case 3:
                self.letters = ["x", "y", "z"]
            case 4:
                self.letters = ["w", "x", "y", "z"]
            case _:
                raise ValueError(f"Incorrect arity: {arity}")

    def _get_S_n(self):
        group = []
        for perm in permutations(self.letters):
            sigma = {}
            for i, letter in enumerate(self.letters):
                sigma[f"{letter}_0"] = f"{perm[i]}_0"
                sigma[f"{letter}_1"] = f"{perm[i]}_1"
            group.append(sigma)
        return group

    def _get_S_n_x_S_n(self):
        group = []
        for perm in permutations(self.letters):
            sigma = {}
            for i, letter in enumerate(self.letters):
                sigma[f"{letter}_0"] = f"{perm[i]}_0"
                sigma[f"{letter}_1"] = f"{perm[i]}_1"
            group.append(sigma)
        return group

    def _get_S_n_x_S_n_x_Z_m(self):
        group = self._get_S_n_x_S_n()
        for p0 in permutations(self.letters):
            for p1 in permutations(self.letters):
                sigma = {}
                for i, letter in enumerate(self.letters):
                    sigma[f"{letter}_0"] = f"{p0[i]}_1"
                    sigma[f"{letter}_1"] = f"{p1[i]}_0"
                group.append(sigma)
        return group

    def get_group(self):
        match self.symmetry_type:
            case "S_n":
                return self._get_S_n()

            case "S_n x S_n":
                return self._get_S_n_x_S_n()

            case "S_n x S_n x Z_m":
                return self._get_S_n_x_S_n_x_Z_m()


def make_group_S4_simultaneous():
    """S_4: одна и та же перестановка w,x,y,z при индексах 0 и 1. |G| = 24."""
    letters = ["w", "x", "y", "z"]
    G = []
    for perm in permutations(letters):
        sigma = {}
        for i, letter in enumerate(letters):
            sigma[f"{letter}_0"] = f"{perm[i]}_0"
            sigma[f"{letter}_1"] = f"{perm[i]}_1"
        G.append(sigma)
    return G


def make_group_S4_S4():
    """S_4 × S_4: независимые перестановки букв при индексах 0 и 1. |G| = 576."""
    letters = ["w", "x", "y", "z"]
    G = []
    for p0 in permutations(letters):
        for p1 in permutations(letters):
            sigma = {}
            for i, letter in enumerate(letters):
                sigma[f"{letter}_0"] = f"{p0[i]}_0"
                sigma[f"{letter}_1"] = f"{p1[i]}_1"
            G.append(sigma)
    return G


def make_group_S4_S4_plus_swap():
    """S_4 × S_4 плюс одновременная замена 0 <-> 1. |G| = 1152."""
    letters = ["w", "x", "y", "z"]
    G = make_group_S4_S4()
    for p0 in permutations(letters):
        for p1 in permutations(letters):
            sigma = {}
            for i, letter in enumerate(letters):
                sigma[f"{letter}_0"] = f"{p0[i]}_1"
                sigma[f"{letter}_1"] = f"{p1[i]}_0"
            G.append(sigma)
    return G
