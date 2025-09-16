
using Models.TC_TRNnetwork
using OrdinaryDiffEq
using Random
using JLD2, MAT
using ProgressMeter

# main program
function main()
# Simulation//Run variables
namesOfNeurons = [["TRN$i" for i in 1:9]; ["TC$i" for i in 1:9]]
numNeurons = length(namesOfNeurons)
startTime  = 0
endTime    = 2000
dt = 0.1

netpath = joinpath(pwd(),"network")
gj   = load_object(joinpath(netpath,"gj.jld2"))
g_L  = load_object(joinpath(netpath,"g_L.jld2"))
bias = load_object(joinpath(netpath,"bias.jld2"))
net_idx = 1

A_noise  = [0.2524 0.2849 0.3380 0.4110 0.4739 0.5579 0.6268 0.5987 0.8465 0.7568 0.7675 0.9334]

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

prog = Progress(length(var_combos),dt=0.5,barglyphs=BarGlyphs("[=> ]"),barlen=35,showspeed=true)

allBlks = [var_combos[(1:perBlk).+(perBlk*(i-1))] for i in 1:numBlks-1]
allBlks = vcat(allBlks, [var_combos[1+(perBlk*(numBlks-1)):end]])

reps = 1500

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
        p.g_L = [g_L[Gc_idx,net_idx]; [0.1 for i in 1:9]]

        ## Inputs
        ### DC
        p.bias = [bias[Gc_idx,net_idx]; [0.3 for i in 1:9]]
        for n=1:p.n
            ### noise
            if startswith(p.names[n],"TRN")
            p.tA[n]  = poissonP(80,endTime)
            p.A[n]   = 0.01.*randn(length(p.tA[n])).+ (0.13 - 0.1A_noise[Gc_idx])
            p.tAI[n] = poissonP(20,endTime)
            p.AI[n]  = 0.01.*randn(length(p.tAI[n])).+(0.15 + 1.35A_noise[Gc_idx])
            else
            p.iexp[n]    = 0.75
            p.ieStart[n] = 1000.0 + I_dt*((n-p.nTRN)-1)
            p.tA[n]  = poissonP(80,endTime)
            p.A[n]   = 0.01.*randn(length(p.tA[n])).+0.13
            p.tAI[n] = poissonP(20,endTime)
            p.AI[n]  = 0.01.*randn(length(p.tAI[n])).+0.15
            end
        end

        ## Synapses
        p.A_TC   = constructConnections(p.nTC, 1.0,0.0,0.5,0.0)
        p.AI_TRN = constructConnections(p.nTRN,1.0,0.0,0.5,0.0)

        p.gj = gj[Gc_idx,net_idx]

        Params[i] = p
    end

    spks = fill([NaN],numNeurons,reps)
    Threads.@threads for i = 1:reps
        p = Params[i]

        prob = ODEProblem(dsim!,u0,(startTime,endTime),p)

        # Start sim
        sol = solve(prob,VCAB3(),saveat=dt,save_idxs=1:p.per_neuron:length(u0))

        # Extract spks
        vm = sol[1:p.n,:]
        t  = sol.t

        for n=1:p.n
            spks[n,i] = findspks(vm[n,:],t)
        end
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

