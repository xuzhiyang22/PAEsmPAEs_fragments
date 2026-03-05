import re
from collections import Counter
from pyteomics import mass
import pandas as pd


def calculate_monoisotopic_mass(formula):  # 输入分子式，计算化合物[M-H]-的精确质量，保留四位小数
    monoisotopic_mass = mass.calculate_mass(formula=formula, charge=-1, monoisotopic=True)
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


def fragment_formula_ESI(element_dict):    # 在ESI-中碎片转化成[M-H]-
    H = {'H': 1}
    fragment_formula_ESI = dict(Counter(element_dict) - Counter(H))
    fragment_formula_ESI = parse_fragment(fragment_formula_ESI) + '-'
    return (fragment_formula_ESI)


def MPs_fragment(element_dict):
    '''
    输入MPs分子式，推断碎片离子
    用M分子式加减和质量计算
    M-H分子式结果输出
    '''

    CO2 = {'C': 1, 'O': 2}
    CO = {'C': 1, 'O': 1}
    H2 = {'H': 2}
    C8H4O3 = {'C': 8, 'H': 4, 'O': 3}

    fragment1 = dict(Counter(element_dict) - Counter(CO2))  # M-H-CO2
    fragment_formula1 = parse_fragment(fragment1)
    fragment_mass1 = calculate_monoisotopic_mass(fragment_formula1)
    fragment_formula1_ESI = fragment_formula_ESI(fragment1)

    fragment2 = dict(Counter(fragment1) - Counter(CO))  # M-H-CO2-CO
    fragment_formula2 = parse_fragment(fragment2)
    fragment_mass2 = calculate_monoisotopic_mass(fragment_formula2)
    fragment_formula2_ESI = fragment_formula_ESI(fragment2)

    fragment_formula3 = 'C8H7O2'  # C8H6O2- 134
    fragment_mass3 = calculate_monoisotopic_mass(fragment_formula3)
    fragment_formula3_ESI = 'C8H6O2-'

    fragment4 = dict(Counter(fragment1) - Counter(H2))  # M-H-CO2-H2
    fragment_formula4 = parse_fragment(fragment4)
    fragment_mass4 = calculate_monoisotopic_mass(fragment_formula4)
    fragment_formula4_ESI = fragment_formula_ESI(fragment4)

    fragment5 = dict(Counter(fragment4) - Counter(CO))  # M-H-CO2-H2-CO
    fragment_formula5 = parse_fragment(fragment5)
    fragment_mass5 = calculate_monoisotopic_mass(fragment_formula5)
    fragment_formula5_ESI = fragment_formula_ESI(fragment5)

    fragment6 = dict(Counter(element_dict) - Counter(C8H4O3) - Counter(H2))  # M-C8H4O3-H2
    fragment_formula6 = parse_fragment(fragment6)
    fragment_mass6 = calculate_monoisotopic_mass(fragment_formula6)
    if fragment_mass6 > 50:
        fragment_formula6_ESI = fragment_formula_ESI(fragment6)
    else:
        fragment_formula6_ESI = 'Nofragment'
        fragment_mass6 = 'Nofragment'
    fragment_formula6_ESI = fragment_formula_ESI(fragment6)

    fragment7 = dict(Counter(fragment6) - Counter(H2))  # M-C8H4O3-H2-H2
    if fragment7.get('H'):
        fragment_formula7 = parse_fragment(fragment7)
        fragment_mass7 = calculate_monoisotopic_mass(fragment_formula7)
        if fragment_mass7 > 50:
            fragment_formula7_ESI = fragment_formula_ESI(fragment7)
        else:
            fragment_formula7_ESI = 'Nofragment'
            fragment_mass7 = 'Nofragment'
    else:
        fragment_formula7_ESI = 'Nofragment'
        fragment_mass7 = 'Nofragment'

    fragment_formula8 = 'C8H4O3'  # C8H3O3- 147
    fragment_mass8 = calculate_monoisotopic_mass(fragment_formula8)
    fragment_formula8_ESI = 'C8H3O3-'

    fragment_formula9 = 'C7H6O2'  # C7H5O2- 121
    fragment_mass9 = calculate_monoisotopic_mass(fragment_formula9)
    fragment_formula9_ESI = 'C7H5O2-'

    fragment_formula10 = 'C7H8O'  # C7H7O- 107
    fragment_mass10 = calculate_monoisotopic_mass(fragment_formula10)
    fragment_formula10_ESI = 'C7H7O-'

    fragment_formula11 = 'C7H6O'  # C7H5O- 105
    fragment_mass11 = calculate_monoisotopic_mass(fragment_formula11)
    fragment_formula11_ESI = 'C7H5O-'

    fragment_formula12 = 'C6H6'  # C6H5- 77
    fragment_mass12 = calculate_monoisotopic_mass(fragment_formula12)
    fragment_formula12_ESI = 'C6H5-'

    fragment_formula13 = 'C8H6O4'  # C8H5O4- 165
    fragment_mass13 = calculate_monoisotopic_mass(fragment_formula13)
    fragment_formula13_ESI = 'C8H5O4-'

    list_formula = [fragment_formula1_ESI, fragment_formula2_ESI, fragment_formula3_ESI, fragment_formula4_ESI,
                    fragment_formula5_ESI, fragment_formula6_ESI, fragment_formula7_ESI, fragment_formula8_ESI,
                    fragment_formula9_ESI, fragment_formula10_ESI, fragment_formula11_ESI, fragment_formula12_ESI,
                    fragment_formula13_ESI]
    list_mass = [fragment_mass1, fragment_mass2, fragment_mass3, fragment_mass4, fragment_mass5, fragment_mass6,
                 fragment_mass7, fragment_mass8, fragment_mass9, fragment_mass10, fragment_mass11, fragment_mass12,
                 fragment_mass13]
    dict_fragment = dict(zip(list_formula, list_mass))

    return dict_fragment


'''
# 示例使用
formula = "C12H14O5"
result = parse_molecular_formula(formula)
precursor_mass = calculate_monoisotopic_mass(formula)
print(formula, 'precursor_mass=%.4f'%(precursor_mass))  # 输出: 母离子分子式和母离子精确质量
fragment = MPs_fragment(result)
print(fragment)
'''

# 读取Excel文件
input_file = 'mPAEsdatabase.xlsx'  # 输入文件名
output_file = 'mPAEs-MPs-fragments.xlsx'  # 输出文件名
df = pd.read_excel(input_file, header=None, usecols=[2])  # 读取Excel文件中的第三列数据
data_all = []
for index, value in df[2].items():  # df[2] 表示第三列
    result = parse_molecular_formula(value)  # 分子式转化为字典形式
    fragment = MPs_fragment(result)  # 输出碎片的精确质量
    data_list = []
    for key, value in fragment.items():
        data_list.append(key)  # 添加键
        data_list.append(value)  # 添加值
    data_all.append(data_list)
df = pd.DataFrame(data_all)  # 将列表转换为DataFrame（每行一个字典的键值对
df.to_excel(output_file, index=False, header=False)  # 将结果写入新的Excel文件
print(f"结果已写入 {output_file}")
