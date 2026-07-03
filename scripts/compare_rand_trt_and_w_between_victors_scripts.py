import pandas as pd

flat = pd.read_csv("/Users/jaspreetsingh/Library/CloudStorage/OneDrive-UniversityofPittsburgh/Clover_Dataset/Clover_Merge/Data_clover_merge/clovers_forHTE_flat.csv")

maindat = pd.read_csv("/Users/jaspreetsingh/Library/CloudStorage/OneDrive-UniversityofPittsburgh/Clover_Dataset/Clover_Merge/Victor's_Data_Folder/data/csv/DATASET.csv")
maindat = maindat[maindat["intervalname"] == "Baseline"][["id", "rand_trt"]]

check = flat[["id", "w"]].merge(maindat, on="id")

print(pd.crosstab(check["w"], check["rand_trt"], margins=True))