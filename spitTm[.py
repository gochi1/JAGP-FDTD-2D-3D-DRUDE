import numpy as np
#csv_line = "-1, Vishal,  Jane, Naga,Emily,Maria"
csv_line = "Name,1, 2,  3.1"
#res0 = ["gfg" for i in range(9)]
def ParsToFloat(csv_line, cnt=10):
    res = csv_line.split(sep=",")
    res0 = []
    for i in range(1,cnt):
        if (i<len(res)):        
            res0.append(float(res[i].strip()))
        else:
            res0.append(None)
    return res0

res0a = ParsToFloat(csv_line,cnt=6)
#res0 = np.array(res0)
print(f"{res0a=}")