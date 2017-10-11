- [Introduction](#introduction)
  - [Calculating compactness and baryonic mass from fits](#Calculating-compactness-and-baryonic-mass-from-fits)
    - [read_samples](#read_samples)
    - [tidal_lambda_from_tilde](#tidal_lambda_from_tilde)
    - [CLove](#CLove)
    - [EOSfit](#EOSfit)
  - [Calculating Mass Ejecta and Velocity of Ejecta from Fits](#Calculating-Mass-Ejecta-and-Velocity-of-Ejecta-from-Fits)
    - [Calculating Mass Ejecta](#Calculating-Mass-Ejecta)
    - [Calculating Velocity of Ejecta](#Calculating-Velocity-of-Ejecta)
  - [Light Curves](#Light-Curves)
    - [Metzger](#Metzger)
    - [WoKo](#WoKo)
    - [Dietrich and Uljevic](#Dietrich-and-Uljevic)

# Introduction

Welcome to the gwemlightcurves review wiki!

Reviewing: `run_parameterized_models_event.py`

For even more information see: https://gwemlightcurves.github.io/examples/index.html

## Calculating compactness and baryonic mass from fits

```python
samples = KNTable.read_samples(opts.posterior_samples)

print "m1: %.5f +-%.5f"%(np.mean(samples["m1"]),np.std(samples["m1"]))
print "m2: %.5f +-%.5f"%(np.mean(samples["m2"]),np.std(samples["m2"]))

# Calc lambdas
samples = samples.calc_tidal_lambda(remove_negative_lambda=True)
# Calc compactness
samples = samples.calc_compactness()
# Calc baryonic mass
samples = samples.calc_baryonic_mass()
```

### read_samples
The first snippet of code to be reviewed is to make sure that the samples are being read correctly and we are using m1_source from samples.

```python
import os
if not os.path.isfile(filename_samples):
    raise ValueError("Sample file supplied does not exist")

data_out = Table.read(filename_samples, format='ascii')

if 'm1_source' in list(data_out.columns):
    data_out['m1'] = data_out['m1_source']
    print 'setting m1 to m1_source'
if 'm2_source' in list(data_out.columns):
    data_out['m2'] = data_out['m2_source']
    print 'setting m2 to m2_source'

if 'dlam_tilde' in list(data_out.columns):
    data_out['dlambdat'] = data_out['dlam_tilde']
    print 'setting dlambdat to dlam_tilde'
if 'lam_tilde' in list(data_out.columns):
    data_out['lambdat'] = data_out['lam_tilde']
    print 'setting lambdat to lam_tilde'
```

**APPROVED**

### tidal_lambda_from_tilde
Next is to make sure the transformation of the parameters in data_out into `lamba1` and `lambda2` values is correct [code](https://gwemlightcurves.github.io/api/gwemlightcurves.KNModels.table.html#gwemlightcurves.KNModels.table.tidal_lambda_from_tilde)


    def tidal_lambda_from_tilde(mass1, mass2, lam_til, dlam_til):
        """
        Determine physical lambda parameters from effective parameters.
        """
        mt = mass1 + mass2
        eta = mass1 * mass2 / mt**2
        q = np.sqrt(1 - 4*eta)

        a = (8./13) * (1 + 7*eta - 31*eta**2)
        b = (8./13) * q * (1 + 9*eta - 11*eta**2)
        c = 0.5 * q * (1 - 13272*eta/1319 + 8944*eta**2/1319)
        d = 0.5 * (1 - 15910*eta/1319 + 32850*eta**2/1319 + 3380*eta**3/1319)

        lambda1 = 0.5 * ((c - d) * lam_til - (a - b) * dlam_til)/(b*c - a*d)
        lambda2 = 0.5 * ((c + d) * lam_til - (a + b) * dlam_til)/(a*d - b*c)

    return lambda1, lambda2

This function is already in lalsuite 

https://versions.ligo.org/cgit/lalsuite/tree/lalinference/python/lalinference/rapid_pe/lalsimutils.py#n787

Looking at https://journals.aps.org/prd/pdf/10.1103/PhysRevD.89.103012

According to equation 5:

    lamba_til = 8/13[(1+7eta+31eta^2)(lambda1+lambda2)+ sqrt(1-4eta)(1+9eta+11eta^2)(lambda1-lambda2)]

and equation 6:

    delta_lamba_til = 1/2[sqrt(1-4eta)(1-13272/1319 eta + 8944/1319 eta^2)(lambda1+lambda2)+ (1-15910/1319 eta + 32850/1319 eta^2 + 3380/1319 eta^3)(lambda1-lambda2)]

Let us make the first substitution made above

    q = np.sqrt(1 - 4*eta)

Equation 5:

    lamba_til = 8/13[(1+7eta+31eta^2)(lambda1+lambda2)+ q(1+9eta+11eta^2)(lambda1-lambda2)]

Equation 6:

    delta_lamba_til = 1/2[q(1-13272/1319 eta + 8944/1319 eta^2)(lambda1+lambda2)+ (1-15910/1319 eta + 32850/1319 eta^2 + 3380/1319 eta^3)(lambda1-lambda2)]

Let us make the second substitution made above

    a = (8./13) * (1 + 7*eta - 31*eta**2)
    b = (8./13) * q * (1 + 9*eta - 11*eta**2)
    c = 0.5 * q * (1 - 13272*eta/1319 + 8944*eta**2/1319)
    d = 0.5 * (1 - 15910*eta/1319 + 32850*eta**2/1319 + 3380*eta**3/1319)

Equation 5:

    lamba_til = a*(lambda1+lambda2)+ b*(lambda1-lambda2)]

Equation 6:

    delta_lamba_til = c(lambda1+lambda2)+ d(lambda1-lambda2)]

Two equations two unknowns
Equation 5:

    lamba_til = a*(lambda1+lambda2)+ b*(lambda1-lambda2)]
    lamba_til = lambda1*a + lambda1*b +lambda2*a - lambda2*b
    lamba_til = lambda1(a + b) +lambda2(a - b)
    [lamba_til - lambda2(a - b)]/(a + b) = lambda1
    
Equation 6:

    delta_lamba_til = c(lambda1+lambda2)+ d(lambda1-lambda2)]
    delta_lamba_til = lambda1(c+ d) +lambda2(c-d)
    [delta_lamba_til -lambda2(c-d)]/(c+ d) = lambda1

Substitute

    [lamba_til - lambda2(a - b)]/(a + b) = [delta_lamba_til -lambda2(c-d)]/(c+ d)
    lamba_til/(a + b) - delta_lamba_til/(c+ d) = lambda2(a - b)/(a + b) - lambda2(c-d)/(c+ d)
    lamba_til/(a + b) - delta_lamba_til/(c+ d) = lambda2[(a - b)/(a + b) - (c-d)/(c+ d)]
    [lamba_til/(a + b) - delta_lamba_til/(c+ d)]/[(a - b)/(a + b) - (c-d)/(c+ d)] = lambda2

Try and make lambda2 less messy

    [lamba_til/(a + b) - delta_lamba_til/(c+ d)]/[(a - q*b)/(a + b) - (c-d)/(c+ d)]

Start with the denominator

    1/[(a - b)/(a + b) - (c-d)/(c+ d)] = ((c + d) (a + b))/(2 (ad - bc)) 

lambda2 becomes

    lambda2 = [lamba_til(c + d) - delta_lamba_til(a + b)]/(2 (ad - bc))
    #from code
    lambda2 = 0.5 * ((c + d) * lam_til - (a + b) * dlam_til)/(a*d - b*c)

**APPROVED**

now solve for lambda2 in terms of lambda1 to get lamda1 out

    [lamba_til- lambda1(a + b)]/(a-b) = lambda2   
     plugged into wolfram alpha and confirmed
     lamda1 =  0.5 * ((c - d) * lam_til - (a - b) * dlam_til)/(b*c - a*d)

**APPROVED**

### CLove

Next the lambda values get pass into [code](https://gwemlightcurves.github.io/api/gwemlightcurves.KNModels.table.html#gwemlightcurves.KNModels.table.CLove) in order to calculate the compactness of the NS from a fit.

    def CLove(lmbda):
        """
        Compactness-Love relation for neutron stars from Eq. (78) of Yagi and Yunes, Phys. Rep. 681, 1 (2017), using the YY coefficients and capping the compactness at the Buchdahl limit of 4/9 = 0.44... (since the fit diverges as lambda \to 0). We also cap the compactness at zero, since it becomes negative for large lambda, though these lambdas are so large that they are unlikely to be encountered in practice. In both cases, we raise an error if it runs up against either of the bounds.

        Input: Dimensionless quadrupolar tidal deformability lmbda
        Output: Compactness (mass over radius, in geometrized units, so the result is dimensionless)
        """

        # Give coefficients
        a0 = 0.360
        a1 = -0.0355
        a2 = 0.000705

        # Compute fit
        lmbda = np.atleast_1d(lmbda)
        ll = np.log(lmbda)
        cc = a0 + (a1 + a2*ll)*ll

        if (cc > 4./9.).any():
            print("Warning: Returned compactnesses > 4/9 = 0.44 ... setting = 4/9")
            cc[cc > 4./9.] = 4./9.
        if (cc < 0.).any():
            print("Warning: Returned compactnesses < 0 ... setting = 0.")
            cc[cc < 0.0] = 0.0

        return cc

The paper referenced is here: https://arxiv.org/pdf/1608.02582.pdf

Perhaps a deeper explanation of why we can use CLove given its first (not super narrow) but relatively narrow application: " The authors investigated three different neutron star (including hybrid star) equations of state with neutron star masses 1.2M≤M≤2M, and found that the relation is approximately universal to within ∼2%" and in this paper "Using the wider set of equations of state considered in this review....The maximum difference for the neutron star sequence is 6.5%" with the coefficients used here.

Coefficients are successfully recovered from the paper
`aYY0= 0.360, aYY1=−0.0355 and aYY2 = 0.000705`

The equation 78 is represented correctly here `cc = a0 + (a1 + a2*ll)*ll` and `np.log` is the natural log.

### EOSfit

Then calculate the baryonic mass from fit using masses and compactness calculated from fit using CLove.
    mb1 = EOSfit(m1,c1)
    mb2 = EOSfit(m2,c2)

Equation to relate EOS and neutron star mass to Baryonic mass [code](https://gwemlightcurves.github.io/api/gwemlightcurves.KNModels.table.html#gwemlightcurves.KNModels.table.EOSfit)

https://arxiv.org/pdf/1708.07714.pdf#equation.5.8


```python
def EOSfit(mns,c):
    mb = mns*(1 + 0.8857853174243745*c**1.2082383572002926)
    return mb
```

**APPROVED**


## Calculating Mass Ejecta and Velocity of Ejecta from Fits

Now that we have correctly calculated Baryonic Mass and compactness from fits to give us a EoS agnostic values, we calculate the Mass Ejecta and Velocity of Mass Ejecta from fits in order to feed into the light curves models.

We need to check `calc_vej` [code](https://gwemlightcurves.github.io/api/gwemlightcurves.EjectaFits.DiUj2017.html#gwemlightcurves.EjectaFits.DiUj2017.calc_vej) and `calc_mej` [code](https://gwemlightcurves.github.io/api/gwemlightcurves.EjectaFits.DiUj2017.html#gwemlightcurves.EjectaFits.DiUj2017.calc_meje) are right:


### Calculating Mass Ejecta 
Mass ejecta is calculated from Tim Dietrich and Maximiliano Ujevic

https://arxiv.org/pdf/1612.03665.pdf#equation.3.1

```python
meje_fit = 10^-3[{a(M2/M1)^(1/3)*((1−2C1)/C1)+b(M2/M1)^n+c(1−M1/M∗1)}M∗1 + (1↔2) +d]
# Fill the (1↔2) part
meje_fit = 10^-3[{a(M2/M1)^(1/3)*((1−2C1)/C1)+b(M2/M1)^n+c(1−M1/M∗1)}M∗1 + {a(M1/M2)^(1/3)*((1−2C2)/C2)+b(M1/M2)^n+c(1−M2/M∗2)}M∗2 +d]
# Distribute in M∗1 and M∗2
meje_fit = 10^-3[aM∗1(M2/M1)^(1/3)*((1−2C1)/C1)+bM∗1(M2/M1)^n+cM∗1(1−M1/M∗1) + aM∗2(M1/M2)^(1/3)*((1−2C2)/C2)+bM∗2(M1/M2)^n+cM∗2(1−M2/M∗2) +d]
# Rearrange to group things together
meje_fit = 10^-3[aM∗1(M2/M1)^(1/3)*((1−2C1)/C1)+ aM∗2(M1/M2)^(1/3)*((1−2C2)/C2) + bM∗1(M2/M1)^n + bM∗2(M1/M2)^n + cM∗1(1−M1/M∗1) + cM∗2(1−M2/M∗2) +d]

tmp1 = a[M∗1(M2/M1)^(1/3)*((1−2C1)/C1))+ M∗2(M1/M2)^(1/3)*((1−2C2)/C2))]
# Code: tmp1=a*((mb1*((m2/m1)**(1.0/3.0))*(1.0-2.0*c1)/c1)+(mb2*((m1/m2)**(1.0/3.0))*(1.0-2.0*c2)/c2))

tmp2 = bM∗1(M2/M1)^n + bM∗2(M1/M2)^n
# Code: tmp2=b*(mb1*((m2/m1)**n)+mb2*((m1/m2)**n))
tmp3 = cM∗1(1−M1/M∗1) + cM∗2(1−M2/M∗2)
# Code: tmp3=c*(mb1*(1.0-m1/mb1)+mb2*(1.0-m2/mb2))

meje_fit = 10^-3[tmp1 + tmp2 + tmp3 +d]
# Code: meje_fit=np.max([tmp1+tmp2+tmp3+d,0])/1000.0
```

https://arxiv.org/pdf/1612.03665.pdf#equation.3.2

    a=−1.35695,  b= 6.11252,  c=−49.43355,  d= 16.1144,  n=−2.5484

**APPROVED**

### Calculating Velocity of Ejecta 

Now we look at the velocity of the ejecta also calculated from

https://arxiv.org/pdf/1612.03665.pdf#equation.3.9

```python
v_ej = sqrt(v_p^2 + v_z^2) (Eq 9)
# Code = np.sqrt(calc_vrho(m1,c1,m2,c2)**2.0+calc_vz(m1,c1,m2,c2)**2.0)
```

**APPROVED**

Now check calc of `v_p` [code](https://gwemlightcurves.github.io/api/gwemlightcurves.EjectaFits.DiUj2017.html#gwemlightcurves.EjectaFits.DiUj2017.calc_vrho) and `v_z` [code](https://gwemlightcurves.github.io/api/gwemlightcurves.EjectaFits.DiUj2017.html#gwemlightcurves.EjectaFits.DiUj2017.calc_vz)

v_p = https://arxiv.org/pdf/1612.03665.pdf#equation.3.5

v_z = https://arxiv.org/pdf/1612.03665.pdf#equation.3.7

```python
v_ρ=[a(M1M2)(1 +c C1)]+ (1↔2) +b (Eq 5)
v_z=[a(M1M2)(1 +c C1)]+ (1↔2) +b (Eq 7)
```

Note `v_p` and `v_z` use the same expression but different coefficients.

```python
v_ρ=[a(M1M2)(1 +c C1)]+ [a(M2M1)(1 +c C2)] +b (Eq 5)
#Code a*((m1/m2)*(1.0+c*c1)+(m2/m1)*(1.0+c*c2))+b
v_z=[a(M1M2)(1 +c C1)]+ [a(M2M1)(1 +c C2)] +b (Eq 7)
# Code a*((m1/m2)*(1.0+c*c1)+(m2/m1)*(1.0+c*c2))+b
```

**APPROVED**

Coefficients for v_p taken from Eq 6 https://arxiv.org/pdf/1612.03665.pdf#equation.3.6

https://arxiv.org/pdf/1612.03665.pdf#equation.3.7

```python
a=−0.219479,  b= 0.444836,  c=−2.67385
# Code a=-0.219479 b=0.444836 c=-2.67385
```

**APPROVED**

Coefficients for v_z taken from Eq 8: https://arxiv.org/pdf/1612.03665.pdf#equation.3.8

```python
a=−0.315585,  b=0.63808,  c=−1.00757
# Code a=-0.315585 b=0.63808 c=-1.00757
```

**APPROVED**

## Light Curves
Finally now that we have calcualted mej and vej from fits appropriately. We must calculate lightcurves. Here I present the review of three of these lightcurves.

### Metzger
[code](https://gwemlightcurves.github.io/_modules/gwemlightcurves/KNModels/io/Me2017.html#calc_lc)
Line by line review complete
In addition, results were compared to a separate implementation of the Metzger model (also reviewed line by line) and give both give consistent results [gwemlightcurves](https://ldas-jobs.ligo.caltech.edu/~scoughlin/Kilonova/review/lightcurve/Metzger_gw_event_gen.png) and [gw_event_gen](https://ldas-jobs.ligo.caltech.edu/~scoughlin/Kilonova/review/lightcurve/Metzger_gwem.png)

### WoKo
[code](https://gwemlightcurves.github.io/_modules/gwemlightcurves/KNModels/io/WoKo2017.html#calc_lc)
Line by line review complete

### Dietrich and Uljevic
[code](https://gwemlightcurves.github.io/_modules/gwemlightcurves/KNModels/io/DiUj2017.html#calc_lc)
Line by line review complete
