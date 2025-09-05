import sys
import blosum as bl

"""
Multiple Sequence Alignment implementation using a progressive alignment approach.
This script aligns multiple biological sequences (like protein sequences) using
a variant of the Needleman-Wunsch algorithm with BLOSUM50 scoring matrix.
"""
class MultipleAlignment(object):
    d = 8 # gap penalty factor
    blosum_50 = bl.BLOSUM(50, default=0) # imported BLOSUM50 substitution matrix that takes char inputs x and y

    # outputs error and quits running. Used later to handle incorrect running
    @staticmethod
    def error(msg) :
        print("Error: " + msg)
        exit(1)

    # substitution score for character pairs
    # e.g. will return -d if one of the two chars is -, returns 0 if both are -,
    # and returns BLOSUM50 score otherwise
    def s(self, x, y):
        """
        Calculates substitution score for a pair of characters.
        - Returns 0 if both characters are gaps
        - Returns -d (gap penalty) if one character is a gap
        - Returns BLOSUM50 score for two amino acids
        """
        if x == '-' and y == '-':
            return 0
        if x == '-' or y == '-':
            return -MultipleAlignment.d
        if x < 'A' or x > 'Z':
            MultipleAlignment.error("s(x,y) called for illegal character x")
        if y < 'A' or y > 'Z':
            MultipleAlignment.error("s(x,y) called for illegal character y")

        return MultipleAlignment.blosum_50[x][y]

    # gap penalty
    def gamma(self, g):
        """
        Calculates the gap penalty for a gap of length g.
        Uses a linear gap penalty model: penalty = gap_length * d
        """
        return -g * MultipleAlignment.d

    # display alignment on screen
    def displayAlignment(self, A):
        """
        Displays a multiple sequence alignment on screen.
        Formats the output to show at most 76 characters per line.
        """
        n = len(A[0])
        columns = 76
        i = 0

        # outputs columns chars per line
        while i < n:
            endcol = i + columns
            if endcol > n:
                endcol = n
            j = 0
            while j < len(A):
                print(A[j][i:endcol])
                j += 1
            print()
            i += columns

    # scores a multiple alignment, using sum-of-pairs scoring with BLOSUM50 matrix
    # and linear gap penalty
    #
    # alignment need to passed as an array of equal length
    def scoreMultipleAlignment(self, A):
        """
        Scores a multiple sequence alignment using sum-of-pairs scoring.
        For each column in the alignment, it calculates the sum of all pairwise
        substitution scores between residues in that column.
        
        Parameters:
            A: Array of strings representing the aligned sequences
            
        Returns:
            float: The total score of the alignment
        """
        n = len(A[0])
        score = 0
        i = 0
        while i < n:
            j = 0
            while j < len(A):
                k = j + 1
                while k < len(A):
                    score += self.s(A[j][i], A[k][i])
                    k += 1
                j += 1
            i += 1
        return score

    # compute alignment between profile X and Y
    #
    # X and Y are arrays of strings
    #
    # optimal alignment of profile X to profile Y is returned as an array of strings
    def computeProfileAlignment(self, X,  Y):
        """
        Computes an optimal alignment between two profiles X and Y.
        A profile can be a single sequence or a set of pre-aligned sequences.
        
        This method implements a variant of the Needleman-Wunsch algorithm adapted
        for profile-to-profile alignment, using dynamic programming.
        
        Parameters:
            X: A profile (single sequence or array of aligned sequences)
            Y: A profile (single sequence or array of aligned sequences)
            
        Returns:
            Array of strings representing the aligned merged profile
        """
        if isinstance(X, list) and isinstance(Y, list):
            # Use full sequence length for matrix dimensions
            n = len(X[0])
            m = len(Y[0])
            # number of strings in x
            nX = len(X)
            nY = len(Y)
            # Initialize dynamic programming matrices:
            # F stores the optimal score at each position
            # P stores traceback information
            F = [[0] * (m + 1) for _ in range(n + 1)]
            P = [[0] * (m + 1) for _ in range(n + 1)]
            i = 0
            while i <= n:
                j = 0
                while j <= m:
                    # Calculate column-to-column alignment scores:
                    # 1. Calculate score for aligning column i-1 of X with gaps
                    # 2. Calculate score for aligning column j-1 of Y with gaps
                    # 3. Calculate score for aligning column i-1 of X with column j-1 of Y
                    scoreXtogap = 0
                    scoreYtogap = 0
                    scoreXtoY = 0
                    if i > 0:
                        k = 0
                        while k < len(X):
                            scoreXtogap += self.s(X[k][i - 1], '-') * len(Y)
                            k += 1
                    if j > 0:
                        k = 0
                        while k < len(Y):
                            scoreYtogap += self.s(Y[k][j - 1], '-') * len(X)
                            k += 1
                    if i > 0 and j > 0:
                        k = 0
                        while k < len(X):
                            l = 0
                            while l < len(Y):
                                x = X[k][i - 1]
                                y = Y[l][j - 1]

                                scoreXtoY += self.s(x, y)
                                l += 1
                            k += 1
                    # Fill dynamic programming matrices using the Needleman-Wunsch recurrence relation
                    if i == 0 and j == 0:
                        F[i][j] = 0
                    elif i == 0:
                        F[i][j] = F[i][j - 1] + scoreYtogap
                        P[i][j] = 2
                    elif j == 0:
                        F[i][j] = F[i - 1][j] + scoreXtogap
                        P[i][j] = 1
                    else:
                        # Initialize with diagonal move (match/mismatch)
                        F[i][j] = F[i - 1][j - 1] + scoreXtoY
                        P[i][j] = 4  # Start with diagonal move as default
                        
                        # Check if horizontal move (gap in X) is better
                        if F[i - 1][j] + scoreXtogap > F[i][j]:
                            F[i][j] = F[i - 1][j] + scoreXtogap
                            P[i][j] = 1  # Set to horizontal move only
                        elif F[i - 1][j] + scoreXtogap == F[i][j]:
                            P[i][j] |= 1  # Add horizontal as an option
                            
                        # Check if vertical move (gap in Y) is better    
                        if F[i][j - 1] + scoreYtogap > F[i][j]:
                            F[i][j] = F[i][j - 1] + scoreYtogap
                            P[i][j] = 2  # Set to vertical move only
                        elif F[i][j - 1] + scoreYtogap == F[i][j]:
                            P[i][j] |= 2  # Add vertical as an option
                    j += 1
                i += 1


            # Traceback phase: reconstruct the optimal alignment
            # Initialize temporary arrays to hold the alignment
            Xtemp = [[' '] * (n + m) for _ in range(nX)]
            Ytemp = [[' '] * (n + m) for _ in range(nY)]
            k = n + m - 1
            i = n
            j = m
            # Traceback through the matrix from bottom right to top left
            while i > 0 or j > 0:  # Continue until we reach the origin
                if j > 0 and (P[i][j] & 2) > 0:  # Check vertical move bit
                    # Insert gaps in X profile and align with column from Y
                    l = 0
                    while l < nX:
                        Xtemp[l][k] = '-'
                        l += 1
                    l = 0
                    while l < nY:
                        Ytemp[l][k] = Y[l][j - 1]
                        l += 1
                    j -= 1
                    k -= 1
                elif i > 0 and (P[i][j] & 1) > 0:  # Check horizontal move bit
                    # Insert gaps in Y profile and align with column from X
                    l = 0
                    while l < nX:
                        Xtemp[l][k] = X[l][i - 1]
                        l += 1
                    l = 0
                    while l < nY:
                        Ytemp[l][k] = '-'
                        l += 1
                    i -= 1
                    k -= 1
                elif i > 0 and j > 0 and (P[i][j] & 4) > 0:  # Check diagonal move bit
                    # Align column from X with column from Y (no gaps)
                    l = 0
                    while l < nX:
                        Xtemp[l][k] = X[l][i - 1]
                        l += 1
                    l = 0
                    while l < nY:
                        Ytemp[l][k] = Y[l][j - 1]
                        l += 1
                    i -= 1
                    j -= 1
                    k -= 1
                else:
                    # This should not happen with correctly constructed matrices
                    # But as a fallback, prioritize diagonal moves
                    if i > 0 and j > 0:
                        # Diagonal move (match/mismatch)
                        l = 0
                        while l < nX:
                            Xtemp[l][k] = X[l][i - 1]
                            l += 1
                        l = 0
                        while l < nY:
                            Ytemp[l][k] = Y[l][j - 1]
                            l += 1
                        i -= 1
                        j -= 1
                    elif i > 0:
                        # Horizontal move (gap in Y)
                        l = 0
                        while l < nX:
                            Xtemp[l][k] = X[l][i - 1]
                            l += 1
                        l = 0
                        while l < nY:
                            Ytemp[l][k] = '-'
                            l += 1
                        i -= 1
                    elif j > 0:
                        # Vertical move (gap in X)
                        l = 0
                        while l < nX:
                            Xtemp[l][k] = '-'
                            l += 1
                        l = 0
                        while l < nY:
                            Ytemp[l][k] = Y[l][j - 1]
                            l += 1
                        j -= 1
                    k -= 1
            
            # Calculate correct alignment length
            length = n + m - k - 1

            # Create the final alignment by combining the X and Y profiles
            Afinal = [[' '] * (length) for _ in range(nX + nY)]
            q = k + 1  # Start from the correct position in the temp arrays
            for pos in range(length):
                l = 0
                while l < nX:
                    Afinal[l][pos] = Xtemp[l][q + pos]
                    l += 1
                l = 0
                while l < nY:
                    Afinal[l + nX][pos] = Ytemp[l][q + pos]
                    l += 1

            A = [None] * (nX + nY)
            l = 0

            # Convert array of characters to array of strings and return
            while l < nX + nY:
                A[l] = ''.join(Afinal[l])
                l += 1
            return A

        # Handle different input types: support single sequence or profile alignment
        elif isinstance(X, str) and isinstance(Y, str):
            # Case 1: Both inputs are single sequences
            Xa = [None] * (1)
            Xa[0] = X
            Ya = [None] * (1)
            Ya[0] = Y
            return self.computeProfileAlignment(Xa, Ya)

        # for when there is a string to array comparison
        elif isinstance(X, str) and isinstance(Y, list):
            # Case 2: First input is a single sequence, second is a profile
            Xa = [None] * (1)
            Xa[0] = X
            return self.computeProfileAlignment(Xa, Y)

        # for when there is an array to string comparison
        elif isinstance(X, list) and isinstance(Y, str):
            # Case 3: First input is a profile, second is a single sequence
            Ya = [None] * (1)
            Ya[0] = Y
            return self.computeProfileAlignment(X, Ya)


    # compute multiple alignment for given set of sequences
    #
    # input sequences are passed as array of strings (can have different length)
    #
    # Resulting multiple alignment must be returned as array of strings
    # (all sequences of equal length, with gap characters inserted where appropriate)
    #
    # this is where lines are selected to align with the preceeding lines, you will likely change this
    # for part 3b
    def computeMultipleAlignment(self, X) :
        """
        Computes a multiple sequence alignment for a set of sequences.
        
        Uses a progressive alignment approach:
        1. Start with the first sequence
        2. Add each remaining sequence one by one to the growing alignment
        
        This simple approach aligns sequences in input order without using
        a guide tree for determining the optimal alignment order.
        
        Parameters:
            X: Array of strings representing the input sequences
            
        Returns:
            Array of strings representing the aligned sequences
        """
        # if the input only has one sequence then do no comparison
        if len(X) <= 1:
            return X

        # Progressive alignment: start with first two sequences, then add each remaining sequence
        A = self.computeProfileAlignment(X[0], X[1])
        i = 2
        while i < len(X):
            A = self.computeProfileAlignment(A, X[i])
            i += 1

        return A

    # main method
    @staticmethod
    def main(Args):
        """
        Main method to run the multiple sequence alignment algorithm.
        
        Reads sequences from a file, constructs a MultipleAlignment object,
        computes the alignment, and displays the results.
        
        Parameters:
            Args: Command-line arguments (optional)
        """
        in_file = None
        
        # If command line arguments are provided, use the first one as the input filename
        inputfilename = "multiple94.txt"
        if len(Args) > 1:
            inputfilename = Args[1]
            
        print("Reading input sequences from file " + inputfilename)

        # read file
        try:
            with open(f'./sequences/{inputfilename}') as f:
                lines = f.readlines()
        except FileNotFoundError:
            MultipleAlignment.error(f"Cannot open file './sequences/{inputfilename}'")

        # get number of sequences in file
        try:
            number_of_sequences = int(lines[0])
        except (ValueError, IndexError):
            MultipleAlignment.error("Invalid file format: first line should contain the number of sequences")

        N = number_of_sequences
        n = int(N)
        print('number of sequence',n)
        X = [None] * (n)
        i = 0

        # Read each sequence from the file and strip whitespace/newlines
        while i < n:
            if i+1 >= len(lines):
                MultipleAlignment.error(f"Expected {n} sequences but found only {i}")
            X[i] = lines[i+1].strip()
            if not X[i]:
                MultipleAlignment.error(f"Empty sequence at position {i+1}")
            i += 1

        # create MultipleAlignment object
        a = MultipleAlignment()

        # function called to construct pairwise alignment for X sequence array
        A = a.computeMultipleAlignment(X)

        print("Computed alignment:")
        a.displayAlignment(A)
        print("Score of alignment: " + str(a.scoreMultipleAlignment(A)))


if __name__=="__main__":
    MultipleAlignment.main(sys.argv)