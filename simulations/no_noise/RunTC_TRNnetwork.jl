
using Models.TC_TRNnetwork
using OrdinaryDiffEq
using Random
using JLD2, MAT
using ProgressMeter

# main program
function main()
# Simulation//Run variables
namesOfNeurons = [["TRN$i" for i in 1:9]; ["TC$i" for i in 1:9]; ["CTX$i" for i in 1:1]]
numNeurons = length(namesOfNeurons)
startTime  = 0
endTime    = 2000
dt = 0.1

netpath = joinpath(pwd(),"network")
gj   = load_object(joinpath(netpath,"gj.jld2"))
g_L  = load_object(joinpath(netpath,"g_L.jld2"))
bias = load_object(joinpath(netpath,"bias.jld2"))
net_idx = 1

## Initial conditions
u0, per_neuron = initialconditions(numNeurons)

## vars
var_I_dt   = 10.0:10:50
var_Gc_idx = axes(gj,1)

var_names = ["I_dt","Gc_idx"]
var_combos = allcombinations(var_I_dt,var_Gc_idx)

## Save//Run vars
perBlk = 1
numBlks = Int(ceil(length(var_combos)/perBlk))

allBlks = [var_combos[(1:perBlk).+(perBlk*(i-1))] for i in 1:numBlks-1]
allBlks = vcat(allBlks, [var_combos[1+(perBlk*(numBlks-1)):end]])

reps = 150

prog = Progress(length(var_combos)*reps,dt=0.5,barglyphs=BarGlyphs("[=> ]"),barlen=35,showspeed=true)

varpath = joinpath(pwd(),"vars")
if ~isdir(varpath)
    mkdir(varpath)

    tmpBlk = 1
    save_object(joinpath(varpath,"tmpBlk.jld2"),tmpBlk)

    D_vars = Dict("namesOfNeurons"=>namesOfNeurons,
        "tspan"=>[convert(Float64,startTime), convert(Float64,endTime)],
        "dt"=>dt,
        "perBlk"=>convert(Float64,perBlk),
        "reps"=>convert(Float64,reps),
        "var_names"=>var_names,
        "var_combos"=>[convert(Float64,tup[k]) for tup in var_combos, k in 1:length(var_names)])
    matwrite(joinpath(varpath,"sim_vars.mat"),D_vars)
else
    tmpBlk = load_object(joinpath(varpath,"tmpBlk.jld2"))
end

datapath = joinpath(pwd(),"data")
if ~isdir(datapath)
    mkdir(datapath)
end

# Start running blocks
while tmpBlk <= numBlks
    Blk2run = allBlks[tmpBlk]
    numVars = length(Blk2run)

    if isfile(joinpath(varpath,"rng$tmpBlk.jld2"))
        # load existing rng stream
        rng = load_object(joinpath(varpath,"rng$tmpBlk.jld2"))
        copy!(Random.default_rng(), rng)
    else
        # save rng state
        rng = copy(Random.default_rng())
        save_object(joinpath(varpath,"rng$tmpBlk.jld2"),rng)
    end

    Data = Vector{spkData}(undef,numVars)
    for ii = 1:numVars

    ## deconstruct vars
    I_dt, Gc_idx = Blk2run[ii]

    ## Initialize simParams
    Params = Vector{simParams}(undef,reps)
    for i = 1:reps
        p = simParams(names=namesOfNeurons,n=numNeurons,per_neuron=per_neuron)

        # Vars
        p.g_L = [g_L[Gc_idx,net_idx]; [0.1 for i in 1:9]; [0.1 for i in 1:1]]

        ## Inputs
        ### DC
        p.bias = [bias[Gc_idx,net_idx]; [0.3 for i in 1:9]; [0.3 for i in 1:1]]
        for n=1:p.n
            if startswith(p.names[n],"TC")
            p.iexp[n]    = 0.75         
            p.iedecay[n] = 90
            p.ieStart[n] = 1000.0 + I_dt*((n-p.nTRN)-1)
            p.ieStart[n] += 0.05*I_dt*randn() # 5% jitter
            end
        end

        ## Synapses
        p.A_TC_TRN   = constructConnections(p.nTC, 1.0,0.0,0.5,0.0)
        p.AI_TRN_TC  = constructConnections(p.nTRN,1.0,0.0,0.5,0.0)

        p.A_TC_CTX   = fill(0.5, 9,1)
        
        p.gj = gj[Gc_idx,net_idx]

        Params[i] = p
    end

    spks = fill([NaN],numNeurons,reps)
    Threads.@threads for i = 1:reps
        p = Params[i]

        prob = ODEProblem(dsim!,u0,(startTime,endTime),p)

        # Start sim
        sol = solve(prob,VCAB3(),saveat=dt,save_idxs=1:p.per_neuron:length(u0))

        # Store Vm Data
        vm = sol[1:p.n,:]
        t  = sol.t

        # Extract spks
        for n=1:p.n
            spks[n,i] = findspks(vm[n,:],t)
        end

        next!(prog)
    end

    # Calculate FR
    FR = zeros(numNeurons,endTime)
    for n=1:numNeurons
        _, FR[n,:] = psthFR(reduce(vcat,spks[n,:]),endTime,reps,31)
    end

    # Store spkData
    Data[ii] = spkData(namesOfNeurons,spks,FR)

    next!(prog)
    end

    # Save spkData
    matwrite(joinpath(datapath,"spkData$tmpBlk.mat"),Dict("spkData"=>Data))

    tmpBlk += 1
    save_object(joinpath(varpath,"tmpBlk.jld2"),tmpBlk)
end
finish!(prog)

nothing
end #main

main()

