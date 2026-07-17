class Pointer:
    def __init__(self, x=-1, y=-1):
        self.coord = (int(x), int(y))

    def __str__(self):
        return "("+str(self.coord[0])+","+str(self.coord[1])+")"

    def set(self, x, y):
        self.coord = (int(x), int(y))

    def x(self):
        return self.coord[0]

    def y(self):
        return self.coord[1]

class Pointer_Array:
    def __init__(self, width, height):
        self.array = []
        self.w = int(width)
        self.h = int(height)
        self._index = 0
        for i in range(self.h):
            self.array.append([])
            for j in range(self.w):
                self.array[i].append(Pointer())
        self.array[0][0] = Pointer(0, 0)
        for i in range(1, self.w):
            self.array[0][i] = Pointer(0, i-1)
        for i in range(1, self.h):
            self.array[i][0] = Pointer(i-1, 0)

    def __len__(self):
        return self.h

    def __getitem__(self, index):
        return self.array[index]
    
    def __iter__(self):
        return self

    def __next__(self):
        if self._index < self.h:
            row = self.array[self._index]
            self._index += 1
            return row
        else:
            raise StopIteration

    def set(self, arr_x, arr_y, pointer_x, pointer_y):
        ax = int(arr_x)
        ay = int(arr_y)
        px = int(pointer_x)
        py = int(pointer_y)
        if ax >= self.w or ax < 0:
            raise ValueError("arr_x value out of bounds of array")
        if ay >= self.h or ay < 0:
            raise ValueError("arr_y value out of bounds of array")
        if px >= self.w or px < 0:
            raise ValueError("pointer_x value out of bounds of array")
        if py >= self.h or py < 0:
            raise ValueError("pointer_y value out of bounds of array")
        self.array[ay][ax] = Pointer(px, py)
