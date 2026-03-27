import random
from itertools import product
import copy

class Polynomial:

	def __init__(self, p, n, val: list):
		if n > len(val) - 1:
			raise IndexError("too few values")
		if n < len(val) - 1:
			raise IndexError("too many values")

		self.p = p
		self.n = n
		# массив val - значения коэфициентов при соответсвующих степенях (index = степень)
		self.val = [(i % p) for i in val]

	def normalize(self):
		# нормализация коэффициентов
		self.val = [(i % self.p) for i in self.val]
		# проверка на 0
		count_zeros = self.val.count(0)
		if count_zeros == len(self.val):
			self.n = 0
			self.val = [0]
			return
		# удаление лидирующих нулей
		for i in range(len(self.val) - 1, -1, -1):
			if self.val[i] != 0:
				self.val = self.val[0:i + 1]
				self.n = len(self.val) - 1
				break


# нахождение обратного элемента перебором (для коэффициетов)
def find_inverse_elem(a: int, p: int):
	for i in range(p):
		if (a * i) % p == 1:
			return i


def sum_Polynomial(a: Polynomial, b: Polynomial):
	if a.p != b.p:
		raise RuntimeError("a.p != b.p")
	max_n = max(a.n, b.n)
	res_val = [0] * (max_n + 1)
	for i in range(a.n + 1):
		res_val[i] += a.val[i]
	for i in range(b.n + 1):
		res_val[i] += b.val[i]
	res = Polynomial(a.p, max_n, res_val)
	return res


def minus_Polynomial(a: Polynomial, b: Polynomial):
	a.n = max(a.n, b.n)
	if a.n >= len(a.val):
		delta = (a.n + 1) - len(a.val)
		a.val += [0] * delta
	for i in range(a.n, -1, -1):
		if i > b.n:
			continue
		a.val[i] -= b.val[i]
	a.normalize()
	return a

# реализация деления многочленов с остатком "столбиком"
def div_Polynomial(a_: Polynomial, b: Polynomial):
	a = copy.deepcopy(a_)
	delta = a.n - b.n
	res_val = [0] * (delta + 1)
	ind = delta
	for i in range(a.n, a.n - (delta + 1), -1):
		if len(a.val) <= i or a.val[i] == 0:
			ind -= 1
			continue
		val = a.val[i] * find_inverse_elem(b.val[-1], b.p)
		minus = [(val * b.val[i]) % a.n for i in range(len(b.val))]
		minus = ([0] * ind) + minus
		a = minus_Polynomial(a, Polynomial(a.p, len(minus) - 1, minus))
		res_val[ind] = val
		ind -= 1
	a.normalize()
	# возвращает частное и остаток от деления
	return Polynomial(a.p, len(res_val) - 1, res_val), a


def mul_Polynomial_ip(a: Polynomial, b: Polynomial, ip: Polynomial):
	# ip - неприводимый многочлен
	len_val = a.n + b.n + 1
	res_val = [0] * len_val
	for i in range(a.n + 1):
		for j in range(b.n + 1):
			res_val[i + j] += a.val[i] * b.val[j]
	res = Polynomial(a.p, len_val - 1, res_val)
	temp, res = div_Polynomial(res, ip)
	return res


def mul_Polynomial(a: Polynomial, b: Polynomial):
	len_val = a.n + b.n + 1
	res_val = [0] * len_val
	for i in range(a.n + 1):
		for j in range(b.n + 1):
			res_val[i + j] += a.val[i] * b.val[j]
	res = Polynomial(a.p, len_val - 1, res_val)
	return res


def generate_polynomials(p, n):
	degree = p ** n
	polynomials = [0] * degree
	for i in range(degree):
		polynomials[i] = num_to_poly(p, i)
	return polynomials


def poly_to_num(p: int, polinomial: Polynomial):
	num = 0
	for i in range(len(polinomial.val)):
		num += polinomial.val[i] * (p ** i)
	return num


def num_to_poly(p: int, num: int):
	max_n = 0
	while p ** (max_n + 1) <= num:
		max_n += 1
	res_val = [0] * (max_n + 1)
	for i in range(max_n, -1, -1):
		degree = (p ** i)
		val = num // degree
		num -= val * degree
		res_val[i] = val
	return Polynomial(p, max_n, res_val)

# не понял, чё не работает
def eratosthenes_irreducible(p, n, irreducible: list):
	start = p  # все константы - неприводимы
	degree_max = p ** (n + 1)
	for i in range(start, degree_max):
		if irreducible[i] == 0:
			continue

		irr = num_to_poly(p, i)
		for j in range(start, i):
			if irreducible[j] == 1:
				q, r = div_Polynomial(irr, num_to_poly(p, j))
				if r.val == [0]:
					irreducible[i] = 0
					continue
		next_compl = mul_Polynomial(irr, irr)
		next_compl_num = poly_to_num(p, next_compl)
		while next_compl_num < degree_max:
			irreducible[next_compl_num] = 0
			next_compl = mul_Polynomial(next_compl, irr)
			next_compl_num = poly_to_num(p, next_compl)


def inverse_Polynomial_Euclid(num: Polynomial, ip: Polynomial):  # num < ip
	p = num.p
	q, r, y, n, a, y2, y1 = (num_to_poly(p, 0), num_to_poly(p, 0), num_to_poly(p, 0),
							 ip, num, num_to_poly(p, 0), num_to_poly(p, 1))
	while poly_to_num(p, a) != 1:
		q, r = div_Polynomial(n, a)
		y = minus_Polynomial(y2, mul_Polynomial(q, y1))
		y2 = y1
		y1 = y
		n = a
		a = r
	return y1


class GF_p_n:
	def __init__(self, p, n, ip: Polynomial):
		self.p = p
		self.n = n
		# все многочлены в поле Галуа
		self.polinomials = generate_polynomials(self.p, self.n)
		# мультипликативная группа в поле Галуа
		self.mul_polinomials = self.polinomials[1:]
		self.ip = ip
		# проверка многочлена на неприводимость
		if not is_irreducible(self.ip, self.mul_polinomials):
			raise RuntimeError('not a irreducible polinomial')
		# нахождение циклической группы с образующим элементом
		self.cyclic_group = [0] * len(self.mul_polinomials)
		count_elem = 1
		self.ind_form = 1				# x - first form elem
		self.forming_elem = self.mul_polinomials[self.ind_form]
		self.cyclic_group[0] = Polynomial(self.p, 0, [1])
		self.cyclic_group[1] = self.forming_elem
		while count_elem != len(self.mul_polinomials):
			next_elem = mul_Polynomial_ip(self.cyclic_group[count_elem], self.forming_elem, self.ip)
			if next_elem.val != [1]:
				count_elem += 1
				self.cyclic_group[count_elem] = next_elem
			elif count_elem + 1 == len(self.mul_polinomials):
				break
			else:
				count_elem = 1
				self.ind_form += 1
				self.forming_elem = self.mul_polinomials[self.ind_form]
				self.cyclic_group[1] = self.forming_elem
		# сопоставление многочлена его степени в циклической группе с образующим элементом
		self.cyclic_group_degree = [0] * (len(self.mul_polinomials) + 1)    # больше на 1, чтобы была прямая индексация
		self.cyclic_group_degree[0] = -1                                    # нулевого элемента нет в мультипликативной группе
		for i in range(len(self.mul_polinomials)):
			self.cyclic_group_degree[poly_to_num(self.p, self.cyclic_group[i])] = i


def is_irreducible(a: Polynomial, polinomials: list):
	for i in polinomials[1:]:
		q, r = div_Polynomial(a, i)
		if r.val == [0]:
			return False
	return True

def inverse_Polynomial_degree(GF: GF_p_n, num: Polynomial):
	degree = GF.cyclic_group_degree[poly_to_num(num.p, num)]
	inverse_degree = len(GF.cyclic_group) - degree
	return GF.cyclic_group[inverse_degree]


def mul_Polynomial_degree(a: Polynomial, b: Polynomial, GF: GF_p_n):
	degree_a = GF.cyclic_group_degree[poly_to_num(a.p, a)]
	degree_b = GF.cyclic_group_degree[poly_to_num(b.p, b)]
	# проверка на 0
	if degree_a == -1 or degree_b == -1:
		return Polynomial(2, 0, [0])
	mul_degree = (degree_a + degree_b) % len(GF.cyclic_group)
	return GF.cyclic_group[mul_degree]


def div_Polynomial_degree(a: Polynomial, b: Polynomial, GF: GF_p_n):
	degree_a = GF.cyclic_group_degree[poly_to_num(a.p, a)]
	degree_b = GF.cyclic_group_degree[poly_to_num(b.p, b)]
	div_degree = (degree_a - degree_b) % len(GF.cyclic_group)
	return GF.cyclic_group[div_degree]


def ascii_to_binary(string):
	binary_representation = ''.join(format(ord(char), '08b') for char in string)
	return binary_representation

def binary_string_to_bits(binary_string):
	return [int(bit) for bit in binary_string]

def binary_to_ascii(binary_string):
	bytes_list = [binary_string[i:i + 8] for i in range(0, len(binary_string), 8)]
	ascii_characters = [chr(int(byte, 2)) for byte in bytes_list]
	return ''.join(ascii_characters)


class Afinne_Cipher:

	def __init__(self, GF: GF_p_n):
		self.GF = GF
		self.k = random.choice(self.GF.mul_polinomials)
		self.b = random.choice(self.GF.polinomials)
		self.n = GF.n

	def encode(self, s: str):
		result = []
		bin_s = ascii_to_binary(s)
		if len(bin_s) % self.n != 0:
			bin_s += '0' * (self.n - len(bin_s) % self.n)
		bin_s_arr = binary_string_to_bits(bin_s)
		# разбиение бинарного текста на блоки по n и зашифрование
		start = 0
		end = start + self.n
		while end <= len(bin_s):
			val = bin_s_arr[start:end]
			part = Polynomial(GF.p, len(val) - 1, val)
			en_part = sum_Polynomial(mul_Polynomial_degree(self.k, part, GF), self.b)
			en_part.val += [0] * (self.n - len(en_part.val))
			result += en_part.val
			start = end
			end += self.n
		res_str_bin = ''.join(map(str, result))
		res_str = binary_to_ascii(res_str_bin)
		return res_str

	def decode(self, s: str):
		result = []
		inverse_k = inverse_Polynomial_degree(self.GF, self.k)
		bin_s = ascii_to_binary(s)
		len_s = len(bin_s)
		if len(bin_s) % self.n != 0:
			bin_s += '0' * (self.n - len(bin_s) % self.n)
		bin_s_arr = binary_string_to_bits(bin_s)
		# разбиение бинарного текста на блоки по n и расшифрование
		start = 0
		end = start + self.n
		while end <= len(bin_s):
			val = bin_s_arr[start:end]
			part = Polynomial(GF.p, len(val) - 1, val)
			dec_part = mul_Polynomial_degree(minus_Polynomial(part, self.b), inverse_k, self.GF)
			dec_part.val += [0] * (self.n - len(dec_part.val))
			result += dec_part.val
			start = end
			end += self.n
		res_str_bin = ''.join(map(str, result))
		res_str = binary_to_ascii(res_str_bin)
		return res_str




# -------------------------------------------------------------------------
# input


random.seed(13)

ip = Polynomial(2, 3, [1, 0, 1, 1])

GF = GF_p_n(2, 3, ip)

text = '''Winston sat in his usual corner, gazing into an empty
glass. Now and again he glanced up at a vast face which eyed
him from the opposite wall. BIG BROTHER IS WATCHING YOU, the caption said. Unbidden, a waiter came and
filled his glass up with Victory Gin, shaking into it a few
drops from another bottle with a quill through the cork. It
was saccharine flavoured with cloves, the speciality of the
cafe.'''

ac = Afinne_Cipher(GF)
en_text = ac.encode(text)
print(en_text)
print()
dec_text = ac.decode(en_text)
print(dec_text)

