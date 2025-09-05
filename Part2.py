from NW_Part1 import Alignment
import numpy as np

seqs = []
# filename prompt in terminal
f = input('filename: ')
# open file and add sequences to seqs list
with open(f'sequences/{f}') as file:
    lines = file.readlines()[1:]
    for line in lines:
        line = line.strip('\n')
        seqs.append(line)

# function creates score matrix
def score_matrix(sequence):
    # create empty matrix
    n = len(sequence)
    matrix = np.zeros((n,n))
    # iterates through sequences
    for i in range(n):
        for j in range(i,n):
            try:
                # alignment and score calculation
                a = Alignment(sequence[i], sequence[j])
                a.compute_alignment()
                score = a.score_alignment()
            except (ValueError, IndexError):
                score = np.nan
            # add score to matrix symmetrically
            matrix[i][j] = score
            matrix[j][i] = score
    return matrix

# print results
try:
    score_matrix(seqs)
    print('Computing Alignment for ' + str(len(seqs)) + ' Sequences in ' + str(f) + '...')
    print('Total Comparisons: ' + str(score_matrix(seqs).size))
    print(score_matrix(seqs))
# print error message
except Exception as e:
    print(f'Error occurred: {e}')
