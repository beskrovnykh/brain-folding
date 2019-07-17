import sys
import subprocess

cmd = "magick.exe convert " + sys.argv[1] + " " + sys.argv[2]
subprocess.call(cmd.split(), shell=False)
