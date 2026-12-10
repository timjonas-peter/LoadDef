module calculate_static_limit
    using CSV
    using DataFrames
    using Polynomials

    function read_love_number_tables()
        files = filter(f -> startswith(basename(f), "lln_toy_model_T"), readdir("../", join = true));
        df_dict = Dict{Float64, DataFrame}();
        for f in files
            # The period in hours will be the Dictionary key, the next line extracts this value from the filename as a Float64:
            key = parse(Float64, match(r"_T([\d.]+)h\.txt", basename(f)).captures[1]);
            value = CSV.read(f, DataFrame; delim = ' ', ignorerepeated = true, header = ["n", "h", "nl", "nk", "h_asymptotic", "nl_asymptotic", "nk_asymptotic"], skipto = 15);

            df_dict[key] = value;
        end

        return df_dict;
    end

    function clean_up_tables!(love_number_data::Dict{Float64, DataFrame})
        # Remove the default value calculation for consistency:
        unwanted_frequencies = [12.42];
        for freq in unwanted_frequencies
            delete!(love_number_data, freq)
        end
        
        # Remove the last 3 columns of every DataFrame:
        for (df_key, df) in love_number_data
            select!(df, Not(["h_asymptotic", "nl_asymptotic", "nk_asymptotic"]));
        end
    end

    function compute_extrapolation(love_number_data::Dict{Float64, DataFrame})
        # First select the minimum number of Love number degrees all DataFrames share, the output table will have this as the maximum Love number degree:
        max_nr_rows = typemax(Int);
        for (df_key, df) in love_number_data
            local_nr_rows = size(df)[1] 
            if local_nr_rows < max_nr_rows
                max_nr_rows = local_nr_rows
            end
        end

        column_vector_template = zeros(Float64, max_nr_rows);
        colnames = ["n", "h", "nl", "nk"];
        df_static = DataFrame([name => column_vector_template for name in colnames]);

        for j in 2:4
            for i in 1:max_nr_rows 
                period_range = sort(collect(keys(love_number_data)));
                frequency_range = 1 ./ period_range .^2
                love_number_values = [love_number_data[T][i, j] for T in period_range];

                p = fit(ArnoldiFit, frequency_range, love_number_values, 3);
                df_static[i, j] = p(0.0);
            end
        end
        df_static[!, "n"] = first(values(love_number_data))[:, "n"][1:max_nr_rows];

        CSV.write("../lln_toy_model_static.csv" , df_static; header = true);
        println("static Love number extrapolation written to ../lln_toy_model_static.csv");

        return df_static;
    end
end

using ..calculate_static_limit

function main()
    value = calculate_static_limit.read_love_number_tables();
    calculate_static_limit.clean_up_tables!(value)
    return calculate_static_limit.compute_extrapolation(value);
end