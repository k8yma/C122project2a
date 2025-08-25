from collections import defaultdict
from typing import List, Dict, Iterable
from tqdm import tqdm

def load_fasta_with_headers(filename: str):
    """loads k-mers and their headers from a fasta file"""
    headers = []
    kmers = []
    with open(filename, "r") as file:
        for line in tqdm(file, desc="Loading k-mers", unit="line"):
            if line.startswith(">"):
                headers.append(line.strip())  #store headers
            else:
                kmers.append(line.strip())  #store corresponding k-mer sequences
    return headers, kmers

def de_bruijn_kmers(k_mers: List[str]) -> Dict[str, List[str]]:
    """forms the de bruijn graph from a collection of k-mers"""
    graph = defaultdict(list)
    for k_mer in tqdm(k_mers, desc="Building De Bruijn graph", unit="k-mer"):
        prefix, suffix = k_mer[:-1], k_mer[1:]
        graph[prefix].append(suffix)
    return graph

def eulerian_path(graph: Dict[str, List[str]]) -> Iterable[str]:
    """finds an eulerian path in a given directed graph"""
    in_degree = defaultdict(int)
    out_degree = defaultdict(int)

    for node, neighbors in tqdm(graph.items(), desc="Calculating degrees", unit="node"):
        out_degree[node] += len(neighbors)
        for neighbor in neighbors:
            in_degree[neighbor] += 1

    start = None
    for node in set(in_degree.keys()).union(set(out_degree.keys())):
        if out_degree[node] - in_degree[node] == 1:
            start = node
            break
    if start is None:
        start = next((node for node in graph if graph[node]), None)

    stack, path = [start], []
    while stack:
        while graph[stack[-1]]:
            stack.append(graph[stack[-1]].pop())
        path.append(stack.pop())

    return path[::-1]

def path_to_genome(path: Iterable[str]) -> str:
    """reconstructs the genome sequence from an eulerian path"""
    path = list(path)
    genome = path[0]
    for suffix in tqdm(path[1:], desc="Reconstructing genome", unit="k-mer"):
        genome += suffix[-1]
    return genome

def string_reconstruction(patterns: List[str]) -> str:
    """reconstructs a genome sequence from its k-mer composition"""
    dB = de_bruijn_kmers(patterns)
    path = eulerian_path(dB)
    text = path_to_genome(path)
    return text

def map_kmers_to_genome(genome: str, kmers: List[str]):
    """finds the start position of each k-mer in the reconstructed genome"""
    kmer_positions = {}
    
    for idx, kmer in enumerate(tqdm(kmers, desc="Mapping k-mers to genome", unit="k-mer")):
        pos = genome.find(kmer)  #find first occurrence of the k-mer
        if pos != -1:
            kmer_positions[idx] = pos  #store index and position
    return kmer_positions

def print_sorted_headers(headers: List[str], kmer_positions: Dict[int, int], output_file="proj2a_final_prediction.txt"):
    """sorts headers by their k-mer positions and saves the final output"""
    sorted_indices = sorted(kmer_positions, key=lambda i: kmer_positions[i])  #sort by genome position
    with open(output_file, "w") as file:
        for i in sorted_indices:
            file.write(f"{headers[i]}\n")  #write sorted headers

def main():
    sequencing_read_file = r"C:\Users\katem\OneDrive\C122\project 2a\project2a_spectrum.fasta"
    
    #load k-mers and headers from file
    headers, k_mers = load_fasta_with_headers(sequencing_read_file)
    
    #reconstruct genome sequence
    predicted_genome = string_reconstruction(k_mers)

    #DEBUG: print reconstructed genome
    genome_output_file = "proj2a_reconstructed_genome.txt"
    with open(genome_output_file, "w") as file:
        file.write(predicted_genome)
    print(f"Genome reconstruction completed")

    #map k-mers to genome positions
    kmer_positions = map_kmers_to_genome(predicted_genome, k_mers)

    #save the final sorted headers
    print_sorted_headers(headers, kmer_positions)

if __name__ == "__main__":
    main()
