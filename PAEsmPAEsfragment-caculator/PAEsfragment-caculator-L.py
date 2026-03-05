import re
from collections import Counter
from pyteomics import mass
import pandas as pd


def calculate_monoisotopic_mass(formula):  # 输入分子式，计算化合物[M+H]+的精确质量，保留四位小数
    monoisotopic_mass = mass.calculate_mass(formula=formula, charge=+1, monoisotopic=True)
    return round(monoisotopic_mass, 4)


def parse_molecular_formula(formula):    # 化合物分子式转化成字典，如'C8H4O3' -> {'C': 8, 'H': 4, 'O': 3}
    pattern = re.compile(r'([A-Z][a-z]*)(\d*)')    # 使用正则表达式匹配元素和对应的个数
    elements = pattern.findall(formula)  # 创建一个字典来存储元素和对应的个数
    element_dict = {}
    for element, count in elements:  # 如果个数为空，则表示该元素的个数为1
        if count == '':
            count = 1
        else:
            count = int(count)
        if element in element_dict:
            element_dict[element] += count
        else:
            element_dict[element] = count  # 将元素和个数存入字典
    return (element_dict)


def parse_fragment(element_dict):    # 将字典形式分子式转化为字符串，{'C':8, 'H':4, 'O':3} -> C8H4O3
    formula = 'C' + str(element_dict['C']) + 'H' + str(element_dict['H']) + 'O' + str(element_dict['O'])
    return (formula)


def fragment_formula_ESI(element_dict):    # 在ESI+中碎片转化成[M+H]+
    H = {'H': 1}
    fragment_formula_ESI = dict(Counter(element_dict) + Counter(H))
    fragment_formula_ESI = parse_fragment(fragment_formula_ESI) + '+'
    return (fragment_formula_ESI)


def PAEsL_fragment(element_dict):
    '''
    输入PAEs分子式，推断碎片离子
    用M分子式加减和质量计算
    M+H分子式结果输出
    '''

    C8H5O3 = {'C': 8, 'H': 5, 'O': 4}
    C2H3 = {'C':2, 'H':3}
    OH2 = {'O':1, 'H':2}
    RR = dict(Counter(element_dict) - Counter(C8H5O3))
    R = {key: value // 2 for key, value in RR.items()}    #    R基团
    if R == {'C':1, 'H':2}:
        fragment_formula1 = 'C10H10O4'    #    C10H11O4+
        fragment_mass1 = calculate_monoisotopic_mass(fragment_formula1)
        fragment_formula1_ESI = 'C10H11O4+'

        fragment_formula2 = 'C9H6O3'    #    C9H7O3+
        fragment_mass2 = calculate_monoisotopic_mass(fragment_formula2)
        fragment_formula2_ESI = 'C9H7O3+'

    elif R == {'C':2, 'H':4}:
        fragment_formula1 = 'C12H14O4'    #    C12H15O4+
        fragment_mass1 = calculate_monoisotopic_mass(fragment_formula1)
        fragment_formula1_ESI = 'C12H15O4+'

        fragment_formula2 = 'C8H4O3'    #    C8H5O3+
        fragment_mass2 = calculate_monoisotopic_mass(fragment_formula2)
        fragment_formula2_ESI = 'C8H5O3+'

    else:
        fragment1 = dict(Counter(element_dict) - Counter(R) - Counter(OH2))  # M+H-OHR
        fragment_formula1 = parse_fragment(fragment1)
        fragment_mass1 = calculate_monoisotopic_mass(fragment_formula1)
        fragment_formula1_ESI = fragment_formula_ESI(fragment1)

        fragment_formula2 = 'C8H4O3'  # C8H5O3+ 149
        fragment_mass2 = calculate_monoisotopic_mass(fragment_formula2)
        fragment_formula2_ESI = 'C8H5O3+'

    list_formula = [fragment_formula1_ESI, fragment_formula2_ESI]
    list_mass = [fragment_mass1, fragment_mass2]
    dict_fragment = dict(zip(list_formula, list_mass))

    return dict_fragment


'''
# 示例使用
formula = "C16H22O4"
result = parse_molecular_formula(formula)
precursor_mass = calculate_monoisotopic_mass(formula)
print(formula, 'precursor_mass=%.4f'%(precursor_mass))  # 输出: 母离子分子式和母离子精确质量
fragment = MPs_fragment(result)
print(fragment)
'''

# 读取Excel文件
input_file = 'PAEsdatabase.xlsx'  # 输入文件名
output_file = 'PAEsL-fragments.xlsx'  # 输出文件名
df = pd.read_excel(input_file, header=None, usecols=[3])  # 读取Excel文件中的第四列数据
data_all = []
for index, value in df[3].items():  # df[2] 表示第四列
    result = parse_molecular_formula(value)  # 分子式转化为字典形式
    fragment = PAEsL_fragment(result)  # 输出碎片的精确质量
    data_list = []
    for key, value in fragment.items():
        data_list.append(key)  # 添加键
        data_list.append(value)  # 添加值
    data_all.append(data_list)
df = pd.DataFrame(data_all)  # 将列表转换为DataFrame（每行一个字典的键值对
df.to_excel(output_file, index=False, header=False)  # 将结果写入新的Excel文件
print(f"结果已写入 {output_file}")

