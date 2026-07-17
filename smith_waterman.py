import pointer_array as pa
import blosum as bl
import re

# class for running the smith-waterman pairwise sequence alignment
class Smith_Waterman:
    # create sequence objects of strings of NA (Nucleic Acid) or AA (Amino Acid) chains
    # and initialize both value array and pointer_arr
    def __init__(self, str_1, str_2, gap_penalty = -1, aa = True, matrix_value = 62):
        # ensure seq_1 is the shorter sequence
        if len(str_1) <= len(str_2):
            self.seq_1 = str_1.upper()
            self.seq_2 = str_2.upper()
        else:
            self.seq_1 = str_2.upper()
            self.seq_2 = str_1.upper()
        # define gap penalty for if there is a gap mismatch in the alignment
        # gap_penalty must be negative
        self.gap_penalty = gap_penalty
        # check validity of sequences
        if aa:
            self.check_valid_aa_chain(self.seq_1)
            self.check_valid_aa_chain(self.seq_2)
        else:
            self.check_valid_na_chain(self.seq_1)
            self.check_valid_na_chain(self.seq_2)
        # define the matrix used for similarity scores for either AA of NA
        if aa:
            self.matrix = bl.BLOSUM(matrix_value)
        else:
            self.matrix = self.create_na_matrix()
        self.width, self.height = len(self.seq_1)+1, len(self.seq_2)+1
        self.value_arr = []
        for i in range(self.height):
            self.value_arr.append([0] * self.width)
        self.pointer_arr = pa.Pointer_Array(self.width, self.height)
        # store maximums for entire array
        self.max = 0
        self.max_coord = pa.Pointer(0, 0)
        # store maximums for each collumn and row
        self.max_in_col = [pa.Pointer(0, 0)] * self.width
        self.max_in_row = [pa.Pointer(0, 0)] * self.height
        # store final alignement of the two sequences
        self.align_1 = ""
        self.align_2 = ""
        # store percent similarity to be calculated once alignment is done
        self.percent_similarity = 0.0

    # calculate the Smith Waterman algorithm on the stored NA or AA chains
    # while using the gap penalty and blosum matrix to calculate scores
    def calculate_sw_algorithm(self):
        # set max value and max coordinates for entire value array
        self.max = 0
        self.max_coord = pa.Pointer(0, 0)
        # iterate over value array in a diagonal faction ignoring top and left margins
        for i in range(self.width + self.height - 3):
            # if i is past the width of the array, start at a lower row
            row = 1
            if i >= self.width - 1:
                row += i - self.width + 2
            # if i is past the width of the array, start at the last column
            col = min(i+1, self.width - 1)
            # start at row and col and iterate down and left finding max value in
            # adjacent cells to set value array, stopping once at last column or row
            while col >= 1 and row < self.height:
                # diagonal value is set using the top left value added to match/mismatch
                # value of the two amino acids at specific index
                diag = self.value_arr[row-1][col-1] \
                    + int(self.matrix[self.seq_1[col-1]][self.seq_2[row-1]])
                # up value is set starting at max in column and calculating each value including gap penalty
                up = self.find_max_in_col(col, row, self.max_in_col[col].y())
                # left value is set starting at max in row and calculating each value including gap penalty
                left = self.find_max_in_row(row, col, self.max_in_row[row].x())
                # best value and value in value array is set to max of 0, diag, up, and left
                best = max(0, diag, up, left)
                self.value_arr[row][col] = best
                # set max in value array and max in column and row if value is larger than current max
                if best > self.max:
                    self.max = best
                    self.max_coord.set(col, row)
                if best >= self.value_arr[self.max_in_col[col].y()][self.max_in_col[col].x()]:
                    self.max_in_col[col] = pa.Pointer(col, row)
                if best >= self.value_arr[self.max_in_row[row].y()][self.max_in_row[row].x()]:
                    self.max_in_row[row] = pa.Pointer(col, row)
                # store pointer value based on where max was calculated from
                if diag == best:
                    self.pointer_arr.set(col, row, col-1, row-1)
                elif up == best:
                    self.pointer_arr.set(col, row, col, row-1)
                elif left == best:
                    self.pointer_arr.set(col, row, col-1, row)
                # increment down and to the left 1 space 
                row += 1
                col -= 1

    # print out the calculated sequence alignment starting at max coordinate
    # based off pointer values including gap in sequences when applicable
    def display_sequence_alignment(self):
        display_1 = self.seq_1[self.max_coord.x():]
        display_2 = self.seq_2[self.max_coord.y():]
        if len(display_1) > len(display_2):
            display_2 += '-' * (len(display_1) - len(display_2))
        elif len(display_1) < len(display_2):
            display_1 += '-' * (len(display_2) - len(display_1))
        row = self.max_coord.y()
        col = self.max_coord.x()
        while row > 0 and col > 0 and self.value_arr[row][col] != 0:
            coord = self.pointer_arr[row][col]
            # check if pointer is pointing diagonal indicating a match
            if coord.x() == col-1 and coord.y() == row-1:
                display_1 = self.seq_1[col-1] + display_1
                display_2 = self.seq_2[row-1] + display_2
                row -= 1
                col -= 1
            # check if pointer is pointing up indicating a gap in seq_1
            elif coord.x() == col and coord.y() == row-1:
                display_1 = "-" + display_1
                display_2 = self.seq_2[row-1] + display_2
                row -= 1
            # check if pointer is pointing left indicating a gap in seq_2
            elif coord.x() == col-1 and coord.y() == row:
                display_1 = self.seq_1[col-1] + display_1
                display_2 = "-" + display_2
                col -= 1
            else:
                raise Exception("Unexpected pointer value")
        # if at the end of seq_1 append the remainder of seq_2 on display along with gaps
        if row > 0 and col == 0:
            display_1 = '-' * row + display_1
            display_2 = self.seq_2[:row] + display_2
        # if at the end of seq_2 append the remainder of seq_1 on display along with gaps
        if col > 0 and row == 0:
            display_1 = self.seq_1[:col] + display_1
            display_2 = '-' * col + display_2
        # if above while loop exits by finding a 0 value append the remainder of both seq_1 and seq_2
        if row > 0 and col > 0:
            while row > 0 or col > 0:
                if col == 0:
                    display_1 = '-' * row + display_1
                    display_2 = self.seq_2[:row] + display_2
                    break
                if row == 0:
                    display_1 = self.seq_1[:col] + display_1
                    display_2 = '-' * col + display_2
                    break
                else:
                    display_1 = self.seq_1[col-1] + display_1
                    display_2 = self.seq_2[row-1] + display_2
                    row -= 1
                    col -= 1
        # set align_1 and align_2 to the sequence alignement done above 
        self.align_1 = display_1
        self.align_2 = display_2
        # return display version of sequence alignment
        return "Sequence 1:" + display_1 + '\n' + "Sequence 2:" + display_2 + '\n'

    # find percentage of similarity between two sequences over the shorter sequence's length
    # both calculate_sw_algorithm and display_sequence_alignment must be run before this method
    def find_percent_similarity_score(self):
        if self.align_1 and self.align_2:
            # use regular expressions to find the first and last characters that are not '-'
            start = re.search(r'[^-]', self.align_1).start()
            end = re.search(r'[^-](?=-*$)', self.align_1).start()
            perfect_sum = 0
            actual_sum = 0
            # calculate the similarity score over the length of the shorter sequence
            for i in range(start, end+1):
                char1 = self.align_1[i]
                char2 = self.align_2[i]
                # if neither characters are gaps increment perfect sum by similarity of matching characters
                # as if there was a perfect match, and increment actual sum by actual similarity of characters
                if char1 != '-' and char2 != '-':
                    perfect_sum += max(0, self.matrix[char1][char1])
                    actual_sum += max(0, self.matrix[char1][char2])
                # if there is a gap in the shorter sequence, decrement actual sum by the gap penalty
                elif char1 == '-' and char2 != '-':
                    actual_sum += self.gap_penalty
                # if there is a gap in the longer sequence, increment the perfect score as if it were a match
                elif char1 != '-' and char2 == '-':
                    perfect_sum += max(0, self.matrix[char1][char1])
            # finally find the percentile similarity score by dividing actual_sum by perfect_sum
            self.percent_similarity = actual_sum / perfect_sum * 100
            return "Similarity Score: " + str(self.percent_similarity) + "%"
        else:
            raise Exception("calculate_sw_algorithm and display_sequence_alignment must both be run before")

    # return the alignment over the length of the short sequence
    def return_peptide_alignment(self):
        start = re.search(r'[^-]', self.align_1).start()
        end = re.search(r'[^-](?=-*$)', self.align_1).start()
        return (self.align_1[start:end+1], self.align_2[start:end+1])

    # return list of boolean values ensuring each phosphorization site is phosphorylatable
    def check_phospho_sites_match(self, site_indexes):
        phospho_aa = {'S', 'T', 'Y'}
        matches = []
        peptide_align, orthomom_align = self.return_peptide_alignment()
        for i, char in enumerate(peptide_align):
            if char == '-':
                for j in range(len(site_indexes)):
                    if site_indexes[j] > i:
                        site_indexes[j] += 1
            if i in site_indexes:
                matches.append(orthomom_align[i] in phospho_aa)
        return matches

    # find maximum value in a cloumn up to the stop value including the gap penalty
    def find_max_in_col(self, col, stop, start = 0):
        value = 0
        for i in range(start, stop):
            temp = self.value_arr[i][col] + (self.gap_penalty * (stop - i))
            if temp > value:
                value = temp
        return value

    # find maximum value in a row up to the stop value including the gap penalty
    def find_max_in_row(self, row, stop, start = 0):
        value = 0
        for i in range(start, stop):
            temp = self.value_arr[row][i] + (self.gap_penalty * (stop - i))
            if temp > value:
                value = temp
        return value

    # check all characters in given chain against invalid nucleic acid characters
    def check_valid_na_chain(self, na_chain):
        #valid_na_values = {'A','C','G','T'}
        invalid_na_values = {'B','D','E','F','H','I','J','K','L','M','N',\
                             'O','P','Q','R','S','U','V','W','X','Y','Z'}
        for char in na_chain:
            if char in invalid_na_values:
                raise Exception("Nucleic acid chain contains invalid character %s" % char)

    # check all characters in given chain against invalid amino acid characters
    def check_valid_aa_chain(self, aa_chain):
        #valid_aa_values = {'A','B','C','D','E','F','G','H','I','J','K','L',\
        #                   'M','N','P','Q','R','S','T','V','W','X','Y','Z'}
        invalid_aa_values = {'O','U'}
        for char in aa_chain:
            if char in invalid_aa_values:
                raise Exception("Amino acid chain contains invalid character %s" % char)

    # create match/mismatch matrix for nucleic acid bases
    def create_na_matrix(self):
        return {'A': {'A': 1.0, 'G': -0.5, 'T': -1.0, 'C': -1.0},
                'G': {'A': -0.5, 'G': 1.0, 'T': -1.0, 'C': -1.0},
                'T': {'A': -1.0, 'G': -1.0, 'T': 1.0, 'C': -0.5},
                'C': {'A': -1.0, 'G': -1.0, 'T': -0.5, 'C': 1.0}}

    # display array with sequence values along top row and left column
    def display_value_array_w_seq(self):
        # print("w:", self.width, ", h:", self.height, sep="")
        # print all characters in sequence 1
        print("-, -, ",end='')
        for char in self.seq_1:
            print(char, end=', ')
        print()
        # print characters in sequence 2 followed by values of array
        first = True
        for i in range(self.height):
            if first:
                if i == 0:
                    print("-,",end='')
                else:
                    print(self.seq_2[i-1], end=',')
                first = False
            for j in range(self.width):
                if self.value_arr[i][j] >= 0 and self.value_arr[i][j] < 10:
                    print(end=' ')
                print(self.value_arr[i][j], end=',')
            first = True
            print()

    # display array of pointer values with index printed along margin
    def display_pointer_array(self):
        print("-, ",end='')
        for i in range(self.width):
            print(i, "     ",sep='',end='')
        print()
        first = True
        for i in range(self.height):
            for j in range(self.width):
                if first:
                    print(i, end=',')
                    first = False
                print(self.pointer_arr[i][j], end=",")
            first = True
            print()

if __name__ == "__main__":
    str_S = "AAAAATGGATCGAACGGCAAAAAAAA"
    str_T = "GGTCGACTACG"
    sw = Smith_Waterman(str_S, str_T, -1, aa = False)
    sw.calculate_sw_algorithm()
    sw.display_value_array_w_seq()
    sw.display_pointer_array()
    print(sw.display_sequence_alignment())
    print(sw.find_percent_similarity_score())
