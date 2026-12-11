"""Run the pinned upstream CLI on permission-cleared drawings, in a separate process."""
import argparse, pathlib, shutil, subprocess
p=argparse.ArgumentParser()
p.add_argument("data_dir",type=pathlib.Path)
p.add_argument("--pages",action="store_true",help="Extract drawings first; then manually validate scale metadata.")
a=p.parse_args()
if not a.data_dir.is_dir():p.error("Data directory does not exist")
cmd="pylithics-pages" if a.pages else "pylithics"
exe=shutil.which(cmd)
if not exe:p.error("Install pinned PyLithics in its own environment first.")
subprocess.run([exe,"--data_dir",str(a.data_dir.resolve())],check=True)
print("Review all output and scale metadata; measurements do not establish chronology.")
