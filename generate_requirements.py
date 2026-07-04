import os
import subprocess
import sys


def list_imported_packages(project_dir):
    """Scans Python files to find all external packages used."""
    imported_packages = set()

    for root, _, files in os.walk(project_dir):
        for file in files:
            if file.endswith(".py"):  
                file_path = os.path.join(root, file)
                print(file_path)
                with open(file_path, "r", encoding="utf-8") as f:
                    for line in f:
                        line = line.strip()
                        if line.startswith("import "):
                            package = line.split()[1].split(".")[0]
                            imported_packages.add(package)
                        elif line.startswith("from "):

                            package = line.split()[1].split(".")[0]
                            imported_packages.add(package)

    return imported_packages


def get_conda_installed_packages():
    """Get the list of packages installed in the current Conda environment."""
    installed_packages = {}
    conda_list_output = subprocess.run(
        ["conda", "list", "--export"],
        capture_output=True,
        text=True,
    )
    if conda_list_output.returncode == 0:
        for line in conda_list_output.stdout.strip().split("\n"):
            if "=" in line:
                package, version = line.split("=")[0], line.split("=")[1]
                installed_packages[package] = version
    return installed_packages


def write_requirements_file(installed_packages, output_file="requirements2.txt"):
    """Write the installed packages and their versions to requirements.txt."""
    with open(output_file, "w", encoding="utf-8") as f:
        for package, version in installed_packages.items():
            f.write(f"{package}=={version}\n")
    print(f"Generated requirements file: {output_file}")


if __name__ == "__main__":
    project_directory = "."  

    print("Scanning Python files for imported packages...")
    imported_packages = list_imported_packages(project_directory)

    if not imported_packages:
        print("No external packages detected.")
    else:
        print(f"Detected imported packages: {imported_packages}")
        print("Checking Conda-installed packages...")

        conda_installed = get_conda_installed_packages()

        installed_and_used = {
            pkg: conda_installed[pkg]
            for pkg in imported_packages if pkg in conda_installed
        }

        if installed_and_used:
            write_requirements_file(installed_and_used)
        else:
            print("No Conda-installed external packages found.")

