from NW_Part1 import Alignment
from Multiple_sequence_alignment import MultipleAlignment
from sklearn.cluster import AgglomerativeClustering
import numpy as np
from math import log
import sys

seqs = []
# filename prompt in terminal
f = input('filename: ')
# open file and add sequences to seqs list
with open(f'sequences/{f}') as file:
    lines = file.readlines()[1:]
    for line in lines:
        line = line.strip('\n')
        seqs.append(line)

# function creates kimura distance matrix
def kimura(sequence):
    # create empty matrix
    n = len(sequence)
    matrix = np.zeros((n, n))
    # iterate through sequences
    for i in range(n):
        for j in range(i, n):
            # assign distance of 0 if same sequence
            if i == j:
                dist = 0.0
            else:
                # alignment of sequences
                a = Alignment(sequence[i], sequence[j])
                a.compute_alignment()
                # convert sequences into strings
                align_i = ''.join(a.xa)
                align_j = ''.join(a.ya)
                # initialise counts for positions scored and exact matches
                positions_scored = 0
                exact_matches = 0
                # iterate through sequences and add to counts
                for k in range(len(align_i)):
                    if align_i[k] != '-' and align_j[k] != '-':
                        positions_scored += 1
                        if align_i[k] == align_j[k]:
                            exact_matches += 1
                # calculate S and D
                s = exact_matches / positions_scored if positions_scored > 0 else 0
                d = 1 - s
                # calculate kimura distance
                try:
                    dist = -log(1 - d - (0.2 * (d ** 2)))
                # in case of error distance is defaulted to 1.0
                except ValueError:
                    dist = 1.0
            # add distance to matrix symmetrically
            matrix[i][j] = dist
            matrix[j][i] = dist
    return matrix

# store kimura distance matrix
kimura_dist = kimura(seqs)

# function creates score matrix
def score_matrix(sequence):
    # create empty matrix
    n = len(sequence)
    matrix = np.zeros((n,n))
    # iterates through sequences
    for i in range(n):
        for j in range(i,n):
            # alignment and score calculation
            a = Alignment(sequence[i], sequence[j])
            a.compute_alignment()
            score = a.score_alignment()
            # add score to matrix symmetrically
            matrix[i][j] = score
            matrix[j][i] = score
    return matrix

# store score matrix
scores = score_matrix(seqs)

# flatten and sort score matrix to get S rand
flat_scores = scores.flatten()
sorted_scores = np.sort(flat_scores)
srand = sorted_scores[0] * 0.5

# function creates feng-doolittle distance matrix
def feng_doolittle(sequence):
    # create empty matrix
    n = len(sequence)
    matrix = np.zeros((n, n))
    # iterate through sequences
    for i in range(n):
        for j in range(i, n):
            # assign score of 0 if same sequence
            if i == j:
                dist = 0.0
            else:
                # alignment of sequences
                a = Alignment(sequence[i], sequence[j])
                a.compute_alignment()
                # assign S obs
                sobs = a.score_alignment()
                # self alignment of sequences
                ii = Alignment(sequence[i], sequence[i])
                jj = Alignment(sequence[j], sequence[j])
                ii.compute_alignment()
                jj.compute_alignment()
                # calculate S max
                smax = (ii.score_alignment() + jj.score_alignment()) / 2
                # calculate feng-doolittle distance
                try:
                    dist = -log((sobs - srand) / (smax - srand))
                # in case of error distance is defaulted to 1.0
                except (ZeroDivisionError, ValueError):
                    dist = 1.0
            # add distance to matrix symmetrically
            matrix[i][j] = dist
            matrix[j][i] = dist
    return matrix

# store feng-doolittle distance matrix
feng_doolittle_dist = feng_doolittle(seqs)

# clustering model
model = AgglomerativeClustering(distance_threshold = 0, metric = 'precomputed', linkage = 'average', n_clusters = None)

# function creates sequence order for MSA
def guide_tree_order(dist_matrix):
    n = dist_matrix.shape[0]
    # cluster distance matrix
    cluster = model.fit(dist_matrix)
    # construct nodes in guide tree
    class TreeNode:
        def __init__(self, index):
            self.index = index
            self.left = None
            self.right = None
    # create dictionary of nodes and index
    nodes = {i: TreeNode(i) for i in range(n)}
    next_node = n
    # merge child nodes and assign nodes to dictionary
    for left, right in cluster.children_:
        node = TreeNode(next_node)
        node.left = nodes[left]
        node.right = nodes[right]
        nodes[next_node] = node
        next_node += 1
    # function performs recursive in-order traversal of tree
    def order(x):
        if x is None:
            return []
        if x.index < n:
            return [x.index]
        return order(x.left) + order(x.right)
    # store last node created as root
    root = nodes[next_node - 1]
    # create sequence order
    return order(root)

# create MSA object
m = MultipleAlignment()

# create MSA sequence order based on kimura guide tree
k_msa_order = guide_tree_order(kimura_dist)
k_ordered_seqs = [seqs[i] for i in k_msa_order]

# create MSA sequence order based on feng_doolittle guide tree
fd_msa_order = guide_tree_order(feng_doolittle_dist)
fd_ordered_seqs = [seqs[i] for i in fd_msa_order]

# compute MSAs
k_msa = m.computeMultipleAlignment(k_ordered_seqs)
fd_msa = m.computeMultipleAlignment(fd_ordered_seqs)

# create txt file of results
with open('MSA_results', 'w') as txt:
    # terminal output redirected to file
    sys.stdout = txt
    # file headers
    print('Reading input sequences from file ' + str(f))
    print('Number of sequences ' + str(len(seqs)))
    # kimura MSA
    print('Computed alignment (Kimura):')
    m.displayAlignment(k_msa)
    print('Score of alignment: ' + str(m.scoreMultipleAlignment(k_msa)))
    # feng-doolittle MSA
    print('Computed alignment (Feng-Doolittle):')
    m.displayAlignment(fd_msa)
    print('Score of alignment: ' + str(m.scoreMultipleAlignment(fd_msa)))
    # restore terminal output to default
    sys.stdout = sys.stdout
