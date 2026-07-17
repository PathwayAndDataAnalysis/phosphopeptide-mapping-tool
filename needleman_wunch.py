import pointer_array as pa

class Needleman_Wunch:
    # create sequence objects of strings of NA or AA chains and
    # initialize both value array and pointer array
    def __init__(self, str_1, str_2, gap_penalty = -1):
        self.seq_1 = str_1.upper()
        self.seq_2 = str_2.upper()
        self.width, self.height = len(self.seq_1)+1, len(self.seq_2)+1
        self.gap_penalty = gap_penalty
        self.value_arr = []
        for i in range(self.height):
            self.value_arr.append([0] * self.width)
        self.initialize_value_array()
        self.pointer_arr = pa.Pointer_Array(self.width, self.height)
        self.align_1 = ""
        self.align_2 = ""

	# given input of two str of NA or AA chains and a cost function for gaps
    # calculate needleman muncsch algroithm and return a grid and optimal path
    def calculate_nw_algorithm(self):
        # iterate over value array in a diagonal faction ignoring top and left margins
        for i in range(self.width + self.height - 3):
            # if i is past the width of the array, start at a lower row
            row = 1
            if i >= self.width - 1:
                row += i - self.width + 2
            # if i is past the width of the array, start at the last column
            col = min(i+1, self.width-1)
            # start at row and col and iterate down and left finding max value in
            # adjacent cells to set value array, stopping once at last column or row
            while col >= 1 and row < self.height:
                diag = self.value_arr[row-1][col-1]
                up = self.value_arr[row-1][col] + self.gap_penalty
                left = self.value_arr[row][col-1] + self.gap_penalty
                # if the nucleic acid matches add 1, otherwise subtract 1
                if self.seq_1[col-1] == self.seq_2[row-1]:
                    diag += 1
                else:
                    diag -= 1
                # best value and value in value array is set to max of diag, up, and left
                best = max(diag, up, left)
                self.value_arr[row][col] = best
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
    
    # print out the calculated sequence alignment based off
    # pointer values including gap in sequences when applicable
    def display_sequence_alignment(self):
        display_1 = ""
        display_2 = ""
        row = self.height-1
        col = self.width-1
        while row > 0 and col > 0:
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
        if row > 0:
            display_1 = '-' * row + display_1
            display_2 = self.seq_2[:row] + display_2
        if col > 0:
            display_1 = self.seq_1[:col] + display_1
            display_2 = '-' * col + display_2
        self.align_1 = display_1
        self.align_2 = display_2
        print("Sequence 1:", display_1)
        print("Sequence 2:", display_2)

    # display array with sequence values along top row and left column
    def display_value_array_w_seq(self):
        print("w:", self.width, ", h:", self.height, sep="")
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
                if self.value_arr[i][j] >= 0:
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
                    print(i,end=',')
                    first = False
                print(self.pointer_arr[i][j], end=",")
            first = True
            print()

    # initialize top row and left column with values based on cost function
    def initialize_value_array(self):
        self.value_arr[0][0] = 0
        # iterate over top row
        for i in range(1, self.width):
            self.value_arr[0][i] = self.value_arr[0][i-1] + self.gap_penalty
        # iterate over left column
        for j in range(1, self.height):
            self.value_arr[j][0] = self.value_arr[j-1][0] + self.gap_penalty
        return self.value_arr

if __name__ == "__main__":
    str_S = "GCATGCG"
    str_T = "AAAAAAGCCTGCGAA"
    nw = Needleman_Wunch(str_S, str_T, -1)
    nw.calculate_nw_algorithm()
    #nw.display_value_array_w_seq()
    #nw.display_pointer_array()
    nw.display_sequence_alignment()
