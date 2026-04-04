"""
Download data_1.2_2.0_x.x_9.4_context_analysis.hdf5 files from ORCD cluster,
where x.x ranges from 1.0 to 2.9.

No special modules needed — runs with system Python 3.6+:
    python3 download_from_engaging.py
"""

import subprocess
import os

tau = 24

remote_host = "mzwang@orcd-login001.mit.edu"
remote_dir = f"/home/mzwang/orcd/scratch/DM_MPI_uvtq/CliMAgen.jl/500modes_UVTQ_circshift_tau{tau:02d}/data/"

folder_parent = "/net/fs06/d3/mzwang/MPI_uvtq/"

folder_normalized = os.path.join(folder_parent, f"DM_Results/data_normalized_Tau{tau:02d}")

os.makedirs(folder_normalized, exist_ok=True)

xx_values = [round(0.1 * i, 1) for i in range(10, 30)]

clean_env = {k: v for k, v in os.environ.items() if k != "LD_LIBRARY_PATH"}

for xx in xx_values:
    filename = f"data_1.2_2.0_{xx:.1f}_9.4_context_analysis.hdf5"
    remote_path = f"{remote_host}:{remote_dir}{filename}"
    local_path = os.path.join(folder_normalized, filename)

    if os.path.exists(local_path):
        print(f"SKIP (exists): {filename}")
        continue

    print(f"Downloading: {filename}")
    result = subprocess.run(
        ["scp", remote_path, local_path],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True,
        env=clean_env,
    )

    if result.returncode == 0:
        print(f"  OK: {filename}")
    else:
        print(f"  FAILED: {filename}")
        print(f"  stderr: {result.stderr.strip()}")

print("Done.")
