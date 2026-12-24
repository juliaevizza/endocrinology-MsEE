#This julia file is designed to handle querying the data sources
#The first order of business is creating a list of receptors to begin analysis
#http://endonet.sybig.de/receptor/list.jsf;jsessionid=d5e9abbe7b7c209c961a1946020c
#https://genexplain.com/endonet/ligand_receptor.html

#It is important to have the a comphrensive list even if we don't have don't 
#have binding data for them all so that we can see how much coverage our
#interaction data base has. Additionally, its worth training the ESM-2 encoder
#on all endocrine receptors even if they aren't all in the interaction 
#training data set. 

#Lead on interactions: https://www.guidetopharmacology.org/GRAC/ReceptorFamiliesForward?type=NHR
#Kd files values and tons of interacting partners! https://www.guidetopharmacology.org/GRAC/ObjectDisplayForward?objectId=620&familyId=96&familyType=NHR
#These even have agonist and antagonists. That should definitely be a data field

#https://www.ebi.ac.uk/chembl/

module Querying

using DataFrames: AbstractDataFrame, nrow

const RESIDUE = Dict(
    'G' => "NCC(=O)",
    'A' => "N[C@@H](C)C(=O)",
    'R' => "N[C@@H](CCCNC(=N)N)C(=O)",
    'N' => "N[C@@H](CC(=O)N)C(=O)",
    'D' => "N[C@@H](CC(=O)O)C(=O)",
    'C' => "N[C@@H](CS)C(=O)",
    'E' => "N[C@@H](CCC(=O)O)C(=O)",
    'Q' => "N[C@@H](CCC(=O)N)C(=O)",
    'H' => "N[C@@H](Cc1c[nH]cn1)C(=O)",
    'I' => "N[C@@H]([C@@H](C)CC)C(=O)",
    'L' => "N[C@@H](CC(C)C)C(=O)",
    'K' => "N[C@@H](CCCCN)C(=O)",
    'M' => "N[C@@H](CCSC)C(=O)",
    'F' => "N[C@@H](Cc1ccccc1)C(=O)",
    'P' => "N1CCC[C@H]1C(=O)",
    'S' => "N[C@@H](CO)C(=O)",
    'T' => "N[C@@H]([C@@H](C)O)C(=O)",
    'W' => "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)",
    'Y' => "N[C@@H](Cc1ccc(O)cc1)C(=O)",
    'V' => "N[C@@H](C(C)C)C(=O)",
    'U' => "N[C@@H](C[SeH])C(=O)",
)


function sequence_to_smiles(seq::AbstractString)
    s = uppercase(filter(!isspace, seq))
    isempty(s) && return nothing
    all(c -> haskey(RESIDUE, c), s) || return nothing
    return join(RESIDUE[c] for c in s) * "O"
end



"Sequence for an accession (full UniProt entry, one chain), or nothing."
function uniprot_id_to_sequence(id)
    for url in ("https://rest.uniprot.org/uniprotkb/$id.fasta",
                "https://www.ebi.ac.uk/proteins/api/proteins/$id")
        fasta = read(`curl -sL --max-time 30 -H "Accept: text/x-fasta" $url`, String)
        startswith(fasta, ">") && return join(split(fasta, '\n')[2:end])
    end
    return nothing
end

function hor_name_to_smiles(name)

    ## clean name: try the raw name first, then simpler variants
    variants = unique([
        strip(name),
        strip(replace(name, r"\(.*?\)" => "")),    # drop parentheses: "anandamide (20:4, n-6)"
        replace(strip(name), r"^[LD]-" => ""),     # "L-glutamate" -> "glutamate"
        replace(strip(name), "-" => " "),
    ])

    ## query pubchem, return the first variant that hits
    for v in variants
        isempty(v) && continue
        url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/" *
              replace(v, " " => "%20", "/" => "%2F", "," => "%2C") *
              "/property/SMILES/TXT"
        out = try
            read(`curl -sL --max-time 30 $url`, String)
        catch
            ""
        end
        lines = filter(!isempty, strip.(split(out, '\n')))
        if !isempty(lines) && !occursin("Status:", out) && !occursin("PUGREST", out)
            return String(first(lines))
        end
        sleep(0.25)                      # PubChem allows about 5 requests per second
    end

    return nothing                       # no variant matched
end


"""
    add_sequences(df, col; newcol = :sequence, retry = true) -> DataFrame

Returns a copy of `df` with `newcol` filled from the UniProt IDs in column `col`.
Each distinct accession is downloaded once. Values:
  * the sequence string
  * `missing`  when the ID is "empty0" (no UniProt ID to look up)
  * `nothing`  when the lookup failed (retried once when `retry = true`)
"""
function add_receptor_sequences(df:: AbstractDataFrame)

    ## add a new column named receptor_AA_sequences, initialized to nothing
    df.receptor_AA_sequences = Vector{Union{Nothing,Missing,String}}(nothing, nrow(df))

    cache = Dict{String,Union{Nothing,String}}()

    ## iterate over the data frame
    for i in 1:nrow(df)
        id = df.rec_uniprot[i]

        ### skip: no UniProt ID, or a list of IDs like "['P35348', 'P35368']"
        if id == "empty0" || startswith(id, "[")
            df.receptor_AA_sequences[i] = missing
            continue
        end

        ### if not in cache, query and add to cache
        if !haskey(cache, id)
            cache[id] = uniprot_id_to_sequence(id)
        end

        ### fill the row from the cache
        df.receptor_AA_sequences[i] = cache[id]
    end

    return df
end




function add_ligand_SMILES(df:: AbstractDataFrame)

    ## add a new column named receptor_AA_sequences, initialized to nothing
    df.ligand_SMILES = Vector{Union{Nothing,Missing,String}}(nothing, nrow(df))

    cache = Dict{String,Union{Nothing,String}}()

    ## iterate over the data frame
    for i in 1:nrow(df)

        name = df.hor_name[i]
        uniprot = df.hor_uniprot[i]

        if startswith(name, "[")
            df.ligand_SMILES[i] = missing
            continue
        end

        ### if not in cache, query and add to cache
        if !haskey(cache, name)
            if uniprot == "empty0"
                cache[name] = hor_name_to_smiles(name)
            else 
                seq = uniprot_id_to_sequence(uniprot)
                cache[name] = seq === nothing ? nothing : sequence_to_smiles(seq)
            end

        ### fill the row from the cache
        df.ligand_SMILES[i] = cache[name]
        end
    end
    return df
end

end # module