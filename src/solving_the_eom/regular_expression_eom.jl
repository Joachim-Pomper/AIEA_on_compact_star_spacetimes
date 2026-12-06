function wfun1(r, b0, b1, b2, b3, ht0, ht1, ht2, ht3)
  """Evaluate the regularized coefficient h^2 W_1."""
  result = 0 
  result += b0*ht0^2*r^5 
  result += 3*ht0*ht1*r^4 
  result += 2*b0*ht0*r^3 
  result += 6*ht0^2*r^3 
  result += 3*ht1*r^2 
  result += b0*r 
  result += 6*ht0*r
  return result
end


function wfun2(r, b0, b1, b2, b3, ht0, ht1, ht2, ht3)
  """Evaluate the regularized coefficient h^2 W_2."""
  result = 0 
  result += 1/12*b0^2*ht0^2*r^6 
  result += 2/3*b1*ht0^2*r^5 
  result += 11/6*b0*ht0*ht1*r^5 
  result += 1/6*b0^2*ht0*r^4 
  result += 14/3*b0*ht0^2*r^4 
  result += 3/4*ht1^2*r^4 
  result += 2*ht0*ht2*r^4 
  result += 4/3*b1*ht0*r^3 
  result += 11/6*b0*ht1*r^3 
  result += 28/3*ht0*ht1*r^3 
  result += 1/12*b0^2*r^2 
  result += 17/3*b0*ht0*r^2 
  result += 5*ht0^2*r^2 
  result += 2*ht2*r^2 
  result += 2/3*b1*r 
  result += 19/3*ht1*r 
  result += b0 
  result += 2*ht0
  return result
end


function wfun3(r, b0, b1, b2, b3, ht0, ht1, ht2, ht3)
  """Evaluate the regularized coefficient h^2 W_3."""
  result = 0 
  result -=1/12*b0^3*ht0^2*r^7 
  result -= 1/4*b0*b1*ht0^2*r^6 
  result -= 1/12*b0^2*ht0*ht1*r^6 
  result -= 1/6*b0^3*ht0*r^5 
  result -= 1/4*b0^2*ht0^2*r^5 
  result += 1/6*b2*ht0^2*r^5 
  result += 7/12*b1*ht0*ht1*r^5 
  result += 1/6*b0*ht1^2*r^5 
  result += 7/12*b0*ht0*ht2*r^5 
  result -= 1/2*b0*b1*ht0*r^4 
  result += 11/6*b1*ht0^2*r^4 
  result -= 1/12*b0^2*ht1*r^4 
  result += 13/4*b0*ht0*ht1*r^4 
  result -= 1/12*b0^3*r^3 
  result -= 1/3*b0^2*ht0*r^3 
  result += 3*b0*ht0^2*r^3 
  result += 1/4*ht1*ht2*r^4 
  result += 1/2*ht0*ht3*r^4 
  result += 1/3*b2*ht0*r^3 
  result += 7/12*b1*ht1*r^3 
  result += 1/6*ht1^2*r^3 
  result += 7/12*b0*ht2*r^3 
  result += 11/6*ht0*ht2*r^3 
  result -= 1/4*b0*b1*r^2 
  result += 5/2*b1*ht0*r^2 
  result += 31/12*b0*ht1*r^2 
  result -= 5/6*ht0*ht1*r^2 
  result -= 1/12*b0^2*r 
  result += 7/3*b0*ht0*r 
  result -= ht0^2*r 
  result += 1/2*ht3*r^2 
  result += 1/6*b2*r 
  result += 4/3*ht2*r 
  result += 2/3*b1 
  result -= 2/3*ht1
  return result
end


function default_ht1mb1dr_fun(r, ht1, b1)
  """Evaluate (ht1-b1)/r expression."""
  result = (ht1 - b1)/r
  return result
end


function wfun4(r, b0, b1, b2, b3, ht0, ht1, ht2, ht3, ht1mb1dr)
  """Evaluate h^2 W_4 using a supplied implementation of (ht1-b1)/r."""
  result = 0 
  result += 1/12*b0^3*ht0^2*r^6 
  result += 1/4*b0*b1*ht0^2*r^5 
  result += 1/12*b0^2*ht0*ht1*r^5 
  result += 1/6*b0^3*ht0*r^4 
  result += 1/4*b0^2*ht0^2*r^4 
  result -= 1/6*b2*ht0^2*r^4 
  result -= 7/12*b1*ht0*ht1*r^4 
  result -= 1/6*b0*ht1^2*r^4 
  result -= 7/12*b0*ht0*ht2*r^4 
  result += 1/2*b0*b1*ht0*r^3 
  result -= 11/6*b1*ht0^2*r^3 
  result += 1/12*b0^2*ht1*r^3 
  result -= 13/4*b0*ht0*ht1*r^3 
  result += 1/12*b0^3*r^2 
  result += 1/3*b0^2*ht0*r^2 
  result -= 3*b0*ht0^2*r^2 
  result -= 1/4*ht1*ht2*r^3 
  result -= 1/2*ht0*ht3*r^3 
  result -= 1/3*b2*ht0*r^2 
  result -= 7/12*b1*ht1*r^2 
  result -= 1/6*ht1^2*r^2 
  result -= 7/12*b0*ht2*r^2 
  result -= 11/6*ht0*ht2*r^2 
  result += 1/4*b0*b1*r 
  result -= 5/2*b1*ht0*r 
  result -= 31/12*b0*ht1*r 
  result += 5/6*ht0*ht1*r 
  result += 1/12*b0^2 
  result -= 7/3*b0*ht0 
  result += ht0^2 
  result -= 1/2*ht3*r 
  result -= 1/6*b2 
  result -= 4/3*ht2
  result += 2/3*ht1mb1dr
  return result
end


function source_gb_fun(r, b0, b1, b2, b3, ht0, ht1, ht2, ht3)
  """Evaluate the regularized Gauss-Bonnet source: S_GB = r*E."""
  result = 0 
  result += 2*b0^2*ht0^2*r^5 
  result += 4*b1*ht0^2*r^4 
  result += 6*b0*ht0*ht1*r^4 
  result += 2*b0^2*ht0*r^3 
  result += 16*b0*ht0^2*r^3 
  result += 4*b1*ht0*r^2 
  result += 4*b0*ht1*r^2 
  result += 12*b0*ht0*r
  return result
end


function source_boxR_fun(r, b0, b1, b2, b3, ht0, ht1, ht2, ht3)
  """Evaluate the regularized box-R source: S_boxR = r*boxR."""
  result = 0 
  result -=1/2*b0^2*b1*ht0^2*r^8 
  result -= 1/4*b0^3*ht0*ht1*r^8 
  result -= b0^3*ht0^2*r^7 
  result -= b1^2*ht0^2*r^7 
  result -= 3/2*b0*b2*ht0^2*r^7 
  result -= 13/4*b0*b1*ht0*ht1*r^7 
  result -= 1/4*b0^2*ht1^2*r^7 
  result -= 3/4*b0^2*ht0*ht2*r^7 
  result -= b0^2*b1*ht0*r^6 
  result -= 29/2*b0*b1*ht0^2*r^6 
  result -= 1/4*b0^3*ht1*r^6 
  result -= 37/4*b0^2*ht0*ht1*r^6 
  result -= 3/2*b0^3*ht0*r^5 
  result -= 16*b0^2*ht0^2*r^5 
  result -= b3*ht0^2*r^6 
  result -= 3*b2*ht0*ht1*r^6 
  result -= 3/4*b1*ht1^2*r^6 
  result -= 2*b1*ht0*ht2*r^6 
  result -= 1/4*b0*ht1*ht2*r^6 
  result -= 1/2*b0*ht0*ht3*r^6 
  result -= 2*b1^2*ht0*r^5 
  result -= 3*b0*b2*ht0*r^5 
  result -= 13*b2*ht0^2*r^5 
  result -= 13/4*b0*b1*ht1*r^5 
  result -= 25*b1*ht0*ht1*r^5 
  result -= 11/4*b0*ht1^2*r^5 
  result -= 3/4*b0^2*ht2*r^5 
  result -= 19/2*b0*ht0*ht2*r^5 
  result -= 1/2*b0^2*b1*r^4 
  result -= 45/2*b0*b1*ht0*r^4 
  result -= 43*b1*ht0^2*r^4 
  result -= 33/4*b0^2*ht1*r^4 
  result -= 87/2*b0*ht0*ht1*r^4 
  result -= 1/2*b0^3*r^3 
  result -= 18*b0^2*ht0*r^3 
  result -= 32*b0*ht0^2*r^3 
  result -= 2*b3*ht0*r^4 
  result -= 3*b2*ht1*r^4 
  result -= 2*b1*ht2*r^4 
  result -= ht1*ht2*r^4 
  result -= 1/2*b0*ht3*r^4 
  result -= 2*ht0*ht3*r^4 
  result -= b1^2*r^3 
  result -= 3/2*b0*b2*r^3 
  result -= 20*b2*ht0*r^3 
  result -= 22*b1*ht1*r^3 
  result -= 4*ht1^2*r^3 
  result -= 9*b0*ht2*r^3 
  result -= 16*ht0*ht2*r^3 
  result -= 8*b0*b1*r^2 
  result -= 48*b1*ht0*r^2 
  result -= 34*b0*ht1*r^2 
  result -= 24*ht0*ht1*r^2 
  result -= 3*b0^2*r 
  result -= 24*b0*ht0*r 
  result -= b3*r^2 
  result -= 2*ht3*r^2 
  result -= 7*b2*r 
  result -= 14*ht2*r 
  result -= 8*b1 
  result -= 16*ht1
  return result
end


function source_cc_fun(r, b0, b1, b2, b3, ht0, ht1, ht2, ht3)
  """Evaluate the regularized Weyl-squared source: S_CC = r*C^2 = r*F."""
  result = 0 
  result += 1/12*b0^4*ht0^2*r^9 
  result += 1/3*b0^2*b1*ht0^2*r^8 
  result += 1/6*b0^3*ht0*ht1*r^8 
  result += 1/6*b0^4*ht0*r^7 
  result += 1/3*b0^3*ht0^2*r^7 
  result += 1/3*b1^2*ht0^2*r^7 
  result += 1/3*b0*b1*ht0*ht1*r^7 
  result += 1/12*b0^2*ht1^2*r^7 
  result += 2/3*b0^2*b1*ht0*r^6 
  result += 2/3*b0*b1*ht0^2*r^6 
  result += 1/6*b0^3*ht1*r^6 
  result += 1/12*b0^4*r^5 
  result += 1/3*b0^3*ht0*r^5 
  result += 1/3*b0^2*ht0^2*r^5 
  result += 2/3*b1^2*ht0*r^5 
  result += 1/3*b0*b1*ht1*r^5 
  result -= 2/3*b1*ht0*ht1*r^5 
  result -= 1/3*b0*ht1^2*r^5 
  result += 1/3*b0^2*b1*r^4 
  result += 2/3*b0*b1*ht0*r^4 
  result -= 1/3*b0^2*ht1*r^4 
  result -= 2/3*b0*ht0*ht1*r^4 
  result += 1/3*b1^2*r^3 
  result -= 2/3*b1*ht1*r^3 
  result += 1/3*ht1^2*r^3
  return result
end
