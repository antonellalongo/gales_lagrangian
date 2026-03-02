#!/usr/bin/env python3

def rewrite_elements(input_file, output_file):
    with open(input_file, "r") as fin, open(output_file, "w") as fout:
        for line in fin:
            # Only process lines starting with "Element"
            if line.startswith("Element"):
                parts = line.split()

                # Remove parts[3] ("quad") and parts[5] ("1")
                # Element ID MAT quad 4 1 ...
                new_parts = parts[:3] + parts[4:5] + parts[6:]

                fout.write(" ".join(new_parts) + "\n")


            else:
                # Copy all other lines unchanged
                fout.write(line)


if __name__ == "__main__":
    input_file = "mesh_192core_old.txt"
    output_file = "mesh_192core.txt"

    rewrite_elements(input_file, output_file)

    print(f"Done! Written modified file to: {output_file}")

