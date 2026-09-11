# Date: 12 January 2021
# Name: AGT Schut
# Title: ForSpace 
#
# Mini model of small (or low) (P2) and tall (P1) plants and bulk
# feeding herbivores (H1) and selective feeding herbivores (H2 on plant species 2)
#
# This listing includes functions for: 
# - initial values (InitForSpace) 
# - parameters (ParmsForSpace) 
# - rates (RatesForSpace) 
# - mass balances (MassBalanceForSpace)

# Define function for Initial conditions of state variables
InitForSpace <- function(P1 = 1.0, # Biomass in tall plant1, g / m2
                         P2 = 1.0, # Biomass in small plant2, g / m2
                         H1 = 1.0, # Herbivore 1 in bulk feeding, g / m2
                         H2 = 1.0  # Herbivore 2 in selective, g / m2
                         ){
  # Gather function arguments in a named vector
  y <- c(P1 = P1, P2 = P2, 
         H1 = H1, H2 = H2,
         BIN = 0, BOUT = 0)
  
  # Return the named vector
  return(y)
}

# Define function to initialize the parameters
ParmsForSpace <- function(IIN = 400.0,   # IIN  incident light intensity in umol photons/(m2*s). 
                          AL1 = 0.4,     # ALi  is the ratio of leaf biomass to total biomass of Pi, expressed in
                          AL2 = 0.7,     #      (g leaves) / (g biomass), often called the LeafWeightRatio (LWR).
                          M1 = 400.0,    # Mi   half saturation constant of nutrient limitation in mg N/kg soil
                          M2 = 200.0,    #      where N stands for nutrient level.
                          PMAX1  = 0.07, # PMAXi maximum rate of photosynthesis in 1/day
                          PMAX2  = 0.04,
                          HSC1 = 50.0,   # HSCi half saturation constant of photosynthesis in umol photons/(m2*s)
                          HSC2 = 10.0,
                          K1 = 0.01,     # Ki: light extinction coefficient of leaves in m2/g leaf. 
                          K2 = 0.03,     # Most often the light extinction coefficient is expressed in m2 soil/m2 of
                                         # leaf. Here, however, it is expressed per gram of leaves.
                          L1 = 0.01,     # Li   plant mortality rate in 1/day. Because of the unit, it is better
                          L2 = 0.005,    #      to speak of a relative mortality rate of the plants.
                          
                          A11 = 0.002,   # Aj1  search rate of herbivore j (A11 is for H1, A21 does not exist)
                          A12 = 0.001,   #      for plant species 1 in m2/(g herbivore * day).
                          A22 = 0.002,   # Aj2  search rate of herbivore j (A12 is for H1 and A22 for H2)
                                         #      for plant species 2 in m2/(g herbivore * day).
                          C1 = 0.01,     # Ci   conversion of leaf biomass into herbivore biomass in g herbivore/g leaf biomass. 
                          C2 = 0.01,
                          MOR1 = 0.002,  # MORi herbivore mortality rate in 1/day. Because of the unit, it is
                          MOR2 = 0.002,  #      better to speak of relative mortality rate of the herbivores.
                          N = 1000.0     # N    is the nutrient level of the soil in mg N/kg soil (values of 50 to 2000).
                          ){
  # Gather function arguments in a named vector
  y <- c(IIN = IIN, AL1 = AL1, AL2 = AL2,
         PMAX1 = PMAX1, PMAX2 = PMAX2,
         HSC1 = HSC1, HSC2 = HSC2,
         K1 = K1, K2 = K2,
         L1 = L1, L2 = L2,
         M1 = M1, M2 = M2,
         A11 = A11, A12 = A12, A22 = A22,
         C1 = C1, C2 = C2,
         MOR1 = MOR1, MOR2 = MOR2,
         N = N)
  
  # Return the named vector
  return(y)
}

# Define function for the rates of change
RatesForSpace <- function(t, y, parms) {
  # use the with() function to be able to access the parameters and states easily
  # remember that the with() function is with(data, expr), where
  # - 'data' is ideally a list with named elements
  #   thus: 'y' and 'parms' are combined using function c and converted using function as.list
  # - 'expr' is an expression (i.e. code) that is evaluated
  #   this can span multiple lines of code when embraced with curly brackets {}
  with(as.list(c(y, parms)), {
    # Auxiliary variables
    # IIN could come from weather data, but is here constant.
    IOUT1 <- IIN   * exp(-K1*AL1*P1) 
    IOUT2 <- IOUT1 * exp(-K2*AL2*P2)
    # umol photons/(m2*s) * exp(m2/g leaf * m2/(g herbivore * day) * g leaf / m2)
    
    # Rate equations
    # HSC: Half Saturation Constant.
    # In R LOG has the base number of e, so is the ln in mathematics (log10 has a base number of 10).
    
    # Plant species, g biomass m-2 d-1
    DP1DT <- (N/(M1 + N)) * (PMAX1/K1) * log((HSC1 + IIN)/(HSC1 + IOUT1)) - 
      L1*P1 - A11*AL1*P1*H1
    DP2DT <- (N/(M2 + N)) * (PMAX2/K2) * log((HSC2 + IOUT1)/(HSC2 + IOUT2)) - 
      L2*P2 - 
      A12*AL2*P2*H1 - 
      A22*AL2*P2*H2
    
    # Herbivore species, g herbivore m-2 d-1
    DH1DT <- C1*(A11*AL1*P1 + A12*AL2*P2)*H1 - MOR1*H1
    DH2DT <- C2*(             A22*AL2*P2)*H2 - MOR2*H2
    
    # Balance terms: all positive terms from rate equations!
    BIN <- (
      (N/(M1 + N)) * (PMAX1 / K1) * log((HSC1 + IIN) / (HSC1 + IOUT1))     # Plant growth (g biom / m2)
      + (N/(M2 + N)) * (PMAX2 / K2) * log((HSC2 + IOUT1) / (HSC2 + IOUT2)) # Plant growth (g biom / m2)
      + A22*AL2*P2*H2                   # H2 growth (g biom / m2)
      + (A11*AL1*P1 + A12*AL2*P2)*H1    # H1 growth (g biom / m2)
    )
    
    # Balance terms: all negative terms from rate equations!
    BOUT <- (
      L1 * P1                           # P1 death, g / m2
      + L2 * P2                         # P2 death, g / m2
      + A11*AL1*P1*H1                   # H1 uptake in g biom / m2
      + A12*AL2*P2*H1 + A22*AL2*P2*H2   # H2 uptake in g biom / m2
      + MOR1 * H1 / C1                  # H1 death in g biom / m2
      + MOR2 * H2 / C2                  # H2 death in g biom / m2
    )
    
    # Gather all rates of change in a vector
    # - the rates should be in the same order as the states (as specified in 'y')
    # - it can be a named vector, but does not need to be
    RATES <- c(DP1DT = DP1DT, DP2DT = DP2DT,
               DH1DT = DH1DT, DH2DT = DH2DT)
    
    # Optional: get in/out flow used to compute mass balances (or set MB <- NULL)
    MB <- c(BIN = BIN, BOUT = BOUT)
    
    # Optional: gather auxiliary variables that should be returned (or set AUX <- NULL)
    # - this should be a named vector or list!
    AUX <- NULL
    
    # Return result as a list
    # - the first element is a vector with the rates of change (in the same order as 'y')
    # - all other elements are (optional) extra output, which should be named
    outList <- list(c(RATES, # the rates of change of the state variables (same order as 'y'!)
                      MB),   # the rates of change of the mass balance terms (or NULL)
                    AUX) # optional additional output per time step
    return(outList)   
    
  })
}

# Define a function that computes the mass balance (returning as data.frame with time and)
MassBalanceForSpace <- function(y, ini, parms){
  # Add "0" to the state variables' names to indicate initial condition
  names(ini) = paste0(names(ini), "0")
  
  # As in the RatesLogistic3 function defined above, we can use the with() function to access elements directly by there name
  # here: 'y' is a deSolve matrix, so it is best to first convert it to a data.frame (using as.data.frame())
  # and then combine it with 'ini' using the function c()
  # and convert to a list using as.list()
  with(as.list(c(as.data.frame(y), ini, parms)), {
    # Balance in g biomass m-2
    # g m-2   
    BAL <- (  H1 / C1  # g herbivore m-2 * g leaf biomass / g herbivore
            + H2 / C2  # g herbivore m-2 * g leaf biomass / g herbivore 
            + P1       # g leaf biomass m-2
            + P2       # g leaf biomass m-2
            - H10 / C1 # g herbivore m-2 * g leaf biomass / g herbivore
            - H20 / C2 # g herbivore m-2 * g leaf biomass / g herbivore
            - P10      # g leaf biomass m-2
            - P20      # g leaf biomass m-2
            + BOUT     # g leaf biomass m-2
            - BIN)     # g leaf biomass m-2
    
    # Gather in data.frame
    MB <- data.frame(time = y[,"time"],
                     BAL = BAL)
    return(MB)
  })
}
