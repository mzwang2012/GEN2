"""
Upload data_1.2_2.0_{gamma}_{delta}_context_analysis.hdf5 files to ORCD cluster,
where gamma ranges from 1.0 to 2.9.

No special modules needed — runs with system Python 3.6+:
    python3 upload_to_engaging.py
"""

import subprocess
import os

tau = 6
gamma_values = [round(0.1 * i, 1) for i in range(10, 20)]
# gamma_values = [4.0]
# delta is from 8.0 to 9.4
# delta_values = [round(0.1 * i, 1) for i in range(80, 95)]
delta_values = [9.4]

remote_host = "mzwang@orcd-login001.mit.edu"
remote_dir = f"/home/mzwang/orcd/scratch/DM_MPI_pr/CliMAgen.jl/50modes_pr_circshift/data/"

folder_parent = "/net/fs06/d3/mzwang/MPI_pr_50modes/"

folder_normalized = os.path.join(folder_parent, f"DM_Results/data_normalized_Tau{tau:02d}")

clean_env = {k: v for k, v in os.environ.items() if k != "LD_LIBRARY_PATH"}

for delta in delta_values:
    for gamma in gamma_values:
        filename = f"data_1.2_2.0_{gamma:.1f}_{delta:.1f}_context.hdf5"
        remote_path = f"{remote_host}:{remote_dir}{filename}"
        local_path = os.path.join(folder_normalized, filename)

        if not os.path.exists(local_path):
            print(f"SKIP (not found locally): {filename}")
            continue

        print(f"Uploading: {filename}")
        result = subprocess.run(
            ["scp", local_path, remote_path],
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
