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

def subtract_ch2_with_steps(formula, list_formula_old, list_mass_old):    # 输入分子式的字典形式，输出-CH2的所有碎片，分子式和质量加到原有输出列表中
    CH2 = {'C': 1, 'H': 2}
    formula = formula.copy()    # 复制原始化学式，避免修改原始数据
    count = 0    # 记录减去的次数
    list_formula_new =list_formula_old    # 原有分子式列表
    list_mass_new = list_mass_old    # 原有质量列表
    fragment_formula7_ESI = fragment_formula_ESI(formula)    # 碎片7，未-CH2操作的分子式
    fragment_mass7 = calculate_monoisotopic_mass(parse_fragment(formula))
    list_formula_new.append(fragment_formula7_ESI)
    list_mass_new.append(fragment_mass7)

    while True:    # 不断减去 CH2，直到某个元素为 0 或负数
        if formula.get('C', 0) == 1 or formula.get('H', 0) <= 2:
            break
        can_subtract = True    # 检查是否满足减去 CH2 的条件
        for element in CH2:
            if formula.get(element, 0) < CH2[element]:
                can_subtract = False
                break    # 如果不满足条件，退出循环
        if not can_subtract:
            break

        for element in CH2:    # 减去 CH2
            formula[element] -= CH2[element]
        count += 1  # 增加计数


        fragment = parse_fragment(formula)
        if formula.get('H') >= 1 and calculate_monoisotopic_mass(fragment) > 50:    # 质量>50且H数量>1再-CH2
            list_formula_new.append(fragment_formula_ESI(formula))
            list_mass_new.append(calculate_monoisotopic_mass(fragment))
    dict_fragment_new = dict(zip(list_formula_new, list_mass_new))    # 和原有字典合并

    return dict_fragment_new


def OHMPs_fragment(element_dict):
    '''
    输入OHMPs分子式，推断碎片离子
    用M分子式加减和质量计算
    M-H分子式结果输出
    '''

    H2O = {'H': 2, 'O': 1}
    H2 = {'H': 2}
    C8H4O3 = {'C': 8, 'H': 4, 'O': 3}

    fragment_formula1 = 'C8H4O3'  # C8H3O3- 147
    fragment_mass1 = calculate_monoisotopic_mass(fragment_formula1)
    fragment_formula1_ESI = 'C8H3O3-'

    fragment_formula2 = 'C7H6O2'  # C7H5O2- 121
    fragment_mass2 = calculate_monoisotopic_mass(fragment_formula2)
    fragment_formula2_ESI = 'C7H5O2-'

    fragment_formula3 = 'C6H6'  # C6H5- 77
    fragment_mass3 = calculate_monoisotopic_mass(fragment_formula3)
    fragment_formula3_ESI = 'C6H5-'

    fragment4 = dict(Counter(element_dict) - Counter(C8H4O3))  # M-C8H4O3
    fragment_formula4 = parse_fragment(fragment4)
    fragment_mass4 = calculate_monoisotopic_mass(fragment_formula4)
    fragment_formula4_ESI = fragment_formula_ESI(fragment4)

    fragment5 = dict(Counter(fragment4) - Counter(H2))  # M-C8H4O3-H2
    fragment_formula5 = parse_fragment(fragment5)
    fragment_mass5 = calculate_monoisotopic_mass(fragment_formula5)
    fragment_formula5_ESI = fragment_formula_ESI(fragment5)

    fragment6 = dict(Counter(fragment4) - Counter(H2O))  # M-C8H4O3-H2-H2O
    if fragment6.get('H'):
        fragment_formula6 = parse_fragment(fragment6)
        fragment_mass6 = calculate_monoisotopic_mass(fragment_formula6)
        if fragment_mass6 > 50:
            fragment_formula6_ESI = fragment_formula_ESI(fragment6)
        else:
            fragment_formula6_ESI = 'Nofragment'
            fragment_mass6 = 'Nofragment'
    else:
        fragment_formula6_ESI = 'Nofragment'
        fragment_mass6 = 'Nofragment'

    list_formula = [fragment_formula1_ESI, fragment_formula2_ESI, fragment_formula3_ESI, fragment_formula4_ESI,
                    fragment_formula5_ESI, fragment_formula6_ESI]
    list_mass = [fragment_mass1, fragment_mass2, fragment_mass3, fragment_mass4, fragment_mass5, fragment_mass6]

    if fragment_mass6 != 'Nofragment' and fragment_mass6 > 63.0084:    # M-C8H4O3-H2O-CH2循环，需要M-C8H4O3-H2O质量>50+CH2
        dict_fragment = subtract_ch2_with_steps(fragment6, list_formula, list_mass)
    else:
        dict_fragment = dict(zip(list_formula, list_mass))

    return dict_fragment


'''
# 示例使用
formula = "C16H22O5"
result = parse_molecular_formula(formula)
precursor_mass = calculate_monoisotopic_mass(formula)
print(formula, 'precursor_mass=%.4f'%(precursor_mass))  # 输出: 母离子分子式和母离子精确质量
fragment = MPs_fragment(result)
print(fragment)
'''

# 读取Excel文件
input_file = 'mPAEsdatabase.xlsx'  # 输入文件名
output_file = 'mPAEs-OHMPs-fragments.xlsx'  # 输出文件名
df = pd.read_excel(input_file, header=None, usecols=[2])  # 读取Excel文件中的第三列数据
data_all = []
for index, value in df[2].items():  # df[2] 表示第三列
    result = parse_molecular_formula(value)  # 分子式转化为字典形式
    fragment = OHMPs_fragment(result)  # 输出碎片的精确质量
    data_list = []
    for key, value in fragment.items():
        data_list.append(key)  # 添加键
        data_list.append(value)  # 添加值
    data_all.append(data_list)
df = pd.DataFrame(data_all)  # 将列表转换为DataFrame（每行一个字典的键值对
df.to_excel(output_file, index=False, header=False)  # 将结果写入新的Excel文件
print(f"结果已写入 {output_file}")
