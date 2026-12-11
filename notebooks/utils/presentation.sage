import IPython.display as disp
def showme(expr, text=None):
    if text:
        disp.display(disp.Math(text.strip()))
    disp.display(disp.Math(latex(expr)))


def subsFHwithFHvec(expr):
    """
    Substitutes f_fun and h_fun such that every derivative becomes its own independet variable.
    This is mostly to provide readability of expressions.
    """
    for k in range(0,4+1):
        expr = expr.subs(diff(f_fun(r),r,k)==f_vec[k])
        expr = expr.subs(diff(h_fun(r),r,k)==h_vec[k])
    return expand(expr)

def subsFHSymbolic(expr, fexpr, hexpr, FH_vec = False):
    """
    Substitutes f and h with a symbolic expression.
    This is mostly to provide readability of expressions.
    """

    if FH_vec == False:
        for k in range(0,4+1):
            expr = expr.subs(diff(f_fun(r),r,k)==diff(fexpr,r,k))
            expr = expr.subs(diff(h_fun(r),r,k)==diff(hexpr,r,k))
    else:
        for k in range(0,4+1):
            expr = expr.subs(f_vec[k]==diff(fexpr,r,k))
            expr = expr.subs(h_vec[k]==diff(hexpr,r,k))
    
    return expand(expr)

def subsPPWithPPVec(expr):
    """
    Substitutes phi_fun and psi_fun such that every derivative becomes its own independet variable.
    This is mostly to provide readability of expressions.
    """
    for k in range(0,4+1):
        expr = expr.subs(diff(phi_fun(r),r,k)==phi_vec[k])
        expr = expr.subs(diff(psi_fun(r),r,k)==psi_vec[k])
    return expand(expr)

def subsPPWithPPSymbolic(expr, phi_expr, psi_expr, pp_vec = False):
    """
    Substitutes phi_fun and psi_fun with a symbolix expression.
    This is mostly to provide readability of expressions.
    """

    if pp_vec == False:
        for k in range(0,4+1):
            expr = expr.subs(diff(phi_fun(r),r,k)==diff(phi_expr,r,k))
            expr = expr.subs(diff(psi_fun(r),r,k)==diff(psi_expr,r,k))
    else:
        for k in range(0,4+1):
            expr = expr.subs(phi_fun[k]==diff(phi_expr,r,k))
            expr = expr.subs(psi_fun[k]==diff(psi_expr,r,k))
    
    return expand(expr)

def disectByPPVec(expr, name):

    coeff_list = []
    for k_phi in range(0, 4+1):
        for k_psi in range(0,4+1):
            coeff_var = phi_vec[k_phi] * psi_vec[k_psi]
            coeff_list.append(coeff_var)

    return disect(expr, coeff_list, name)

def disect(expr, coeff_list, name, expand = True):

    coeff_vals = []
    coeff_vars = []
    for coeff_var in coeff_list:
        if expand:
            expr = expr.expand()
        coeff_val = expr.collect(coeff_var).coefficient(coeff_var)
        coeff_val = coeff_val.expand()
        if not coeff_val==0: 
            coeff_vals.append(coeff_val)
            coeff_vars.append(coeff_var)

    return DisectedDict(coeff_vars, coeff_vals, name)
    
class DisectedDict():

    def __init__(self, coeff_vars, coeff_vals, name = "X", scale = 1):
        self.coeff_vars = coeff_vars
        self.coeff_vals = coeff_vals
        self.scale = scale
        self.name = name

    def __getitem__(self, key):

        if key in self.coeff_vars:
            idx = self.coeff_vars.index(key)
        else: 
            raise Exception(f"{key} is not a coefficient.")
        
        return self.coeff_vals[idx]

    def items(self):

        return zip(self.coeff_vars, self.coeff_vals)

    def expr(self):
         return self.scale * sum( key*value for key, value in self.items())

    def display(self, show_tex=False):

        disp.display(disp.Math(self.name+" ="))
        for idx in range(len(self.coeff_vars)):
            coeff_var = self.coeff_vars[idx]
            coeff_val = self.coeff_vals[idx]
            if show_tex:
                print(r"%s \left( %s\right)"%(latex(self.scale*coeff_var),latex(coeff_val)))
            disp.display(disp.Math(r"+\, %s \left( %s\right)"%(latex(self.scale*coeff_var),latex(coeff_val))))

    def pulloutFactor(self, alpha):

        coeff_vals = []
        for idx in range(len(self.coeff_vars)):
            coeff_vals.append(self.coeff_vals[idx]/alpha)

        return DisectedDict(self.coeff_vars, coeff_vals, self.name, self.scale*alpha)

    def setName(self, new_name):

        self.name = new_name

        return self
    
    def __mul__(self, alpha):

        return DisectedDict(self.coeff_vars, self.coeff_vals, self.name, scale = alpha)

    def __add__(self, disected_dict):

        coeff_vars = copy(self.coeff_vars)
        coeff_vals = copy(self.coeff_vals)
        for idx in range(len(disected_dict.coeff_vars)):
            cv = disected_dict.coeff_vars[idx]
            val = disected_dict.scale*disected_dict.coeff_vals[idx] / self.scale
            if cv in coeff_vars:
                idx_cv = coeff_vars.index(cv)
                coeff_vals[idx_cv] = coeff_vals[idx_cv] + val
            else:
                coeff_vars.append(cv)
                coeff_vals.append(val)
    
        name = self.name + " + " + disected_dict.name
        return DisectedDict(coeff_vars, coeff_vals, name, scale = self.scale)

    def subVal(self, vars, subvals):

        coeff_vars = []
        coeff_vals = []
        for idxv in range(len(self.coeff_vars)):
            expr = self.coeff_vals[idxv]
            for idxs in range(len(vars)):
                var = vars[idxs]
                subval = subvals[idxs]
                expr = expr.subs(var==subval)


            if not(expr == 0):
                coeff_vals.append(expr)
                coeff_vars.append(self.coeff_vars[idxv])

        return DisectedDict(coeff_vars, coeff_vals, self.name, self.scale)

    def simplify(self):

        for idx in range(len(self.coeff_vars)):
            self.coeff_vals[idx] = simplify(self.coeff_vals[idx])

        return self
        
    def expand(self):

        for idx in range(len(self.coeff_vars)):
            self.coeff_vals[idx] = expand(self.coeff_vals[idx])

        return self

    def factor(self):

        for idx in range(len(self.coeff_vars)):
            self.coeff_vals[idx] = factor(self.coeff_vals[idx])

        return self

print("Import functions: subsFHwithFHvec, subsFHSymbolic, subsPPWithPPVec, disectByPPVec, disect")
print("Import class: DisectedDict")