import freefem


def check_tt_variation():
    freefem.run("02-material-evolution.edp", o="check-tt-variation",
                tt=[5, 10, 20, 40, 80, 160, 320],
                dsc="Time steps (tt)", T=0.607, nn=15, pn=0, cleanup=False)


def check_nn_variation():
    freefem.run("02-material-evolution.edp", o="check-nn-variation",
                nn=[2, 5, 10, 20, 40],
                dsc="Mesh size (nn)", T=0.42, tt=160, pn=0, cleanup=False)


def check_nn_large():
    freefem.run("02-material-evolution.edp", o="check-nn-large",
                nn=[80],
                dsc="Mesh size (nn)", T=0.42, tt=160, pn=0, cleanup=False)


def check_t_variation():
    freefem.run("02-material-evolution.edp", o="check-T-variation",
                T=[0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1],
                dsc="Mesh size (nn)", tt=20, nn=20, pn=0, cleanup=True)


def check_l_two_norms():
    freefem.run("02-material-evolution.edp", o="check-l-two-norms",
                nn=[5, 10, 15, 20, 25, 30, 35, 40], tt=10,
                T=0.407, pn=0, cleanup=False)


def check_singularity():
    freefem.run("02-material-evolution.edp", o="check-singularity",
                nn=20, tt=10, T=0.407, pn=10, cleanup=False)


if __name__ == '__main__':
    check_singularity()
