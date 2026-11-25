def parse_cluster_atoms(filename, pattern_a_regex):
    """
    Parses the file to extract Oxygen, H1, H2 coordinates using a flag-based approach,
    and extracts the stabilizing energy for each cluster.
    """
    pattern_a = re.compile(pattern_a_regex)
    
    with open(filename, 'r', encoding='utf-8') as f:
        lines = [line.strip() for line in f if line.strip()]

    cluster_data = {}
    i = 0
    while i < len(lines):
        line = lines[i]
        
        if pattern_a.match(line):
            cluster_name = line
            
            stabilizing_energy = ""
            # Check the next line for stabilizing energy (e.g., E(MP2/aTZ) = ... )
            if i + 1 < len(lines) and "E(" in lines[i + 1]:
                stabilizing_energy = lines[i + 1]
            
            O = []
            H1 = []
            H2 = []
            
            # Find coordinate line (skipping cluster name and energy line if present)
            coord_line_index = i + 2 if i + 1 < len(lines) and "E(" in lines[i + 1] else i + 1
            if coord_line_index < len(lines):
                coord_words = lines[coord_line_index].split()
            else:
                coord_words = []
            
            flag = 0
            j = 0
            while j < len(coord_words):
                word = coord_words[j]
                
                if word == 'O':
                    if j + 3 < len(coord_words):
                        try:
                            coords = [float(x) for x in coord_words[j+1 : j+4]]
                            O.append(coords)
                            flag = 0
                            j += 3
                        except ValueError:
                            pass # Skip if tokens are non-numeric strings
                elif word == 'H' and flag == 0:
                    if j + 3 < len(coord_words):
                        try:
                            coords = [float(x) for x in coord_words[j+1 : j+4]]
                            H1.append(coords)
                            flag += 1
                            j += 3
                        except ValueError:
                            pass
                elif word == 'H' and flag == 1:
                    if j + 3 < len(coord_words):
                        try:
                            coords = [float(x) for x in coord_words[j+1 : j+4]]
                            H2.append(coords)
                            flag = 0
                            j += 3
                        except ValueError:
                            pass
                j += 1
                
            cluster_data[cluster_name] = {
                "stabilizing_energy": stabilizing_energy,
                "O": O,
                "H1": H1,
                "H2": H2
            }
        i += 1

    return cluster_data

#--------------------------------------------------------------------------------------------------
