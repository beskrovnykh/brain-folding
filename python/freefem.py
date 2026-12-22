import re
import subprocess
import os
import time as tm
import numpy as np
import matplotlib.pyplot as plt
import shutil as sh
from PyPDF2 import PdfFileMerger

project_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")


_working_dir = ""
_postfix = ""
_test_dsc = ""


def _args_to_str(args):
    res: str = ""
    for key, val in args.items():
        if not str(val):
            continue
        else:
            res += "-{0} {1} ".format(key, val)
    res.strip()
    return res


def _stringify_item(k, v):
    return k + "-" + str(v).replace(".", "_")


def run(script_name, **args):
    global _postfix, _working_dir, _test_dsc
    group_arg = ""
    group_arg_values = []
    for key, value in args.items():
        if isinstance(value, list):
            group_arg, group_arg_values = key, value
            break
    working_dir_name = args.get("o")
    if not working_dir_name:
        working_dir_name = tm.strftime("%d-%m-%Y-%H-%M-%S")
    args["o"] = working_dir_name  # bad: modify passed args
    cleanup = args.get("cleanup", True)
    _working_dir = os.path.join(project_dir, "output", working_dir_name)  # modify global state
    _test_dsc = args.get("dsc", "")
    _make_dirs(["dat", "ps", "pdf"])
    if not group_arg:
        # need to run script once
        _postfix = args.get("pf", "")  # modify global state
        _run_edp(script_name, _args_to_str(args))
        _process_ps_files(cleanup)
        _process_pdf_files(cleanup)
    else:
        # script will be runned multiple times with values
        postfix = args.get("pf")
        for value in group_arg_values:
            args[group_arg] = value  # modify passed arg, list is replaced by single value)
            if not postfix:
                args["pf"] = _postfix = _stringify_item(group_arg, value)
            else:
                args["pf"] = _postfix = _stringify_item(group_arg, value) + "-" + postfix
            _run_edp(script_name, _args_to_str(args))
            _process_ps_files(cleanup)
            _process_pdf_files(cleanup)
    _process_dat_files(cleanup)
    if cleanup:
        os.chdir(_working_dir)
        sh.rmtree(os.path.join(_working_dir, "ps"))
        sh.rmtree(os.path.join(_working_dir, "dat"))


def _make_dirs(dir_names):
    if os.path.exists(_working_dir):
        sh.rmtree(_working_dir)
    for dir_name in dir_names:
        os.makedirs(os.path.join(_working_dir, dir_name))


def _run_edp(script_file_name, script_params):
    os.chdir(os.path.join(project_dir, "freefem"))
    cmd = "freefem++ -f {0} -nowait -ng {1}".format(script_file_name, script_params)
    print("run script: " + cmd)
    subprocess.call(cmd.split())  # shell=True with a list ran only the first word on Linux/macOS


def _process_ps_files(cleanup=True):
    print("processing ps files: started")
    ps_dir, pdf_dir = os.path.join(_working_dir, "ps"), os.path.join(_working_dir, "pdf")
    os.chdir(ps_dir)
    ps_files = []
    for f in os.listdir("."):
        if os.path.isfile(f) and f.endswith(".ps"):
            ps_files.append(f)
    for ps_file in ps_files:
        pdf_file = os.path.join(pdf_dir, ps_file.replace(".ps", ".pdf"))
        subprocess.call([
            "ps2pdf",
            ps_file,
            pdf_file
        ])
        print("{} successfully converted".format(ps_file))
    print("processing ps files: completed")
    if cleanup:
        for f in ps_files:
            os.remove(f)


def _process_pdf_files(cleanup=True):
    print("processing pdf files: started")
    pdf_dir = os.path.join(_working_dir, "pdf")
    os.chdir(pdf_dir)
    for pattern in ["growth_factor", "stress"]:
        files = []
        for f in os.listdir("."):
            if os.path.isfile(f) \
                    and f.endswith(_postfix + ".pdf") \
                    and f.startswith(pattern):
                files.append(f)
        if not files:
            continue
        merger = PdfFileMerger()
        for f in files:
            print("{} successfully merged".format(f))
            merger.append(f)
        if _postfix:
            out_pdf_name = "{0}-{1}.pdf".format(pattern, _postfix)
        else:
            out_pdf_name = "{0}.pdf".format(pattern)
        merger.write(out_pdf_name)
        merger.close()
        print("processing pdf files: completed")
        if cleanup:
            for f in files:
                os.remove(f)


_num_seq = re.compile(r'[0-9]+')


def _get_first_num_seq_or_zero(s: str):
    res = re.search(_num_seq, s)
    if not res:
        return 0
    else:
        return int(res[0])


def _extract_label(postfix):
    label = ""
    str_pairs = re.findall(r'(\w+)[-](\w+)', postfix)
    for str_pair in str_pairs:
        label += str_pair[0]
        label += " = "
        label += str_pair[1].replace("_", ".")
        label += ", "
    return label.rstrip(", ")


def _process_dat_files(cleanup=True):
    print("processing dat files: started")
    dat_dir = os.path.join(_working_dir, "dat")
    pdf_dir = os.path.join(_working_dir, "pdf")
    os.chdir(dat_dir)
    patterns = ["time-area", "time-w_min", "time-w_max", "time-w_norm", "time-u_norm"]
    dat_files_dict = {}

    for pattern in patterns:
        dat_files = []
        for f in os.listdir("."):
            if os.path.isfile(f) \
                    and f.endswith(".dat") \
                    and f.startswith(pattern):
                dat_files.append(f)
        dat_files_dict[pattern] = sorted(dat_files, key=_get_first_num_seq_or_zero)
    for pattern, dat_files in dat_files_dict.items():
        postfix = ""
        [x_label, y_label] = pattern.split("-")
        for dat_file in dat_files:
            if os.path.isfile(dat_file) \
                    and dat_file.startswith(pattern) \
                    and dat_file.endswith(".dat"):
                postfix = dat_file.replace(pattern, "").replace(".dat", "").strip("-")
                label = _extract_label(postfix)
                x_values, y_values = np.loadtxt(dat_file, delimiter='   ', unpack=True, skiprows=1)
                plt.xlabel(x_label)
                plt.ylabel(y_label)
                plt.title(_test_dsc)
                if not label:
                    plt.plot(x_values, y_values)
                else:
                    plt.plot(x_values, y_values, label=label)
                    plt.legend()
        if len(dat_files) == 1:
            if postfix:
                postfix = "-" + postfix
            plt.savefig(os.path.join(pdf_dir, pattern + postfix + ".pdf"))
        else:
            plt.savefig(os.path.join(pdf_dir, pattern + ".pdf"))
        plt.close()
    print("processing dat files: completed")
    if cleanup:
        for dat_files in dat_files_dict.values():
            for dat_file in dat_files:
                os.remove(dat_file)


def test_runs():
    run("02-material-evolution.edp", dsc="First test", pn=0)
    run("02-material-evolution.edp", dsc="Time steps (tt) = 10", o="test1", pn=5)
    run("02-material-evolution.edp", dsc="Time steps (tt) = 5", o="test2", tt=5, pf="tt-5", pn=0)
    run("02-material-evolution.edp", o="test3", pf="tt-10", pn=5)
    run("02-material-evolution.edp", cleanup=False, o="test4", pf="tt-10", pn=5)
    run("02-material-evolution.edp", cleanup=True, o="test5", pf="tt-10", pn=5)


def test_group_runs():
    run("02-material-evolution.edp", o="group-test1", dsc="mu variation", mu=[0.5, 1.0, 1.5], tt=5, pn=0)
    run("02-material-evolution.edp", o="group-test2", mu=[0.1], tt=5, pn=0, cleanup=True)
    run("02-material-evolution.edp", o="group-test3", mu=[0.1, 0.2], tt=5, pn=2, cleanup=True, pf="tt-5")
    run("02-material-evolution.edp", o="group-test4", mu=[0.1, 0.2], tt=5, pn=2, cleanup=False, pf="tt-5")


if __name__ == '__main__':
    test_runs()
    test_group_runs()
