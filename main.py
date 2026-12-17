import time

from gsdc import Box, Mol, Pot

if __name__ == "__main__":

    bond_length = (1.0 / 3.0) ** (1.0 / 3.0)
    L_chain = 10.0**0.5 * bond_length
    L = L_chain * 11

    box = Box(L, L, 20.0)

    n_x = int(box.x / bond_length)
    n_y = int(box.y / bond_length)
    l_x = box.x / n_x
    l_y = box.y / n_y
    z_0 = -box.z / 2

    pot = Pot(box)

    for i in range(n_x):
        for j in range(n_y):
            pot.add_bead(
                bead_name="S",
                position=(
                    i * l_x + 0.5 * bond_length - box.x / 2,
                    j * l_y + 0.5 * bond_length - box.y / 2,
                    z_0,
                ),
            )

    mol = Mol("(X)1(A)19(B)40")

    for i in range(11):
        for j in range(11):
            pot.add(
                mol,
                fixed_coords={
                    0: (
                        i * L_chain + 0.5 * L_chain - box.x / 2,
                        j * L_chain + 0.5 * L_chain - box.y / 2,
                        z_0 + bond_length,
                    )
                },
                periodic=False,
            )

    solvent = "W"
    # pot.box = Box(10.0, 10.0, 10.0)
    pot.fuller(solvent)
    pot.brew(name="input.gsd")
