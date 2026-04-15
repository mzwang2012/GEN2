import subprocess
import shutil
import os

# Define the file path for 'run_script'
script_file = 'batch_svante'
source_file_base = 'coeff_to_full_field.m'

for i in range(61, 152):
#for i in range(1, 152):
    print(i)

    # Convert 'i' to a two-digit string with leading zeros
    i_str = str(i).zfill(3)

    # Define the target file name based on the current loop iteration
    target_file = f'coeff_to_full_field_{i_str}.m'

    # Copy the source file to the target file
    if target_file != source_file_base:
        shutil.copy(source_file_base, target_file)

    # Read the original script file
    with open(script_file, 'r') as file:
        lines = file.readlines()

    # Modify line 2
    lines[1] = f'#SBATCH --job-name=nc_{i_str}\n'

    # Modify line 20
    lines[19] = f'matlab -nodisplay -nosplash -nodesktop -r "coeff_to_full_field_{i_str}"\n'

    # Write the modified lines back to the file
    with open(script_file, 'w') as file:
        file.writelines(lines)

    # Execute the sbatch command to run the modified script
    subprocess.run(['sbatch', script_file])

    # Optional: wait for the sbatch job to complete before continuing the loop
    # This can be implemented based on your specific requirement

