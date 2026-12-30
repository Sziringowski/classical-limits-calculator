from itertools import permutations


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
