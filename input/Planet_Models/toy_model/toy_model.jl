module averages
        using CSV
        using DataFrames

        # G has units m^3 / (kg * s^2):
        const G = 6.67430e-11;;

        averages_table = CSV.read("./averages.csv", DataFrame);
        R = averages_table[1, 1];
        M = averages_table[1, 2];
        ρ = averages_table[1, 3];
        λ = averages_table[1, 4];
        μ = averages_table[1, 6];

        κ = λ + (2 / 3) * μ;
        V = (3 / (4π)) * (G * M / R);
end

module dimensionless_parameters
        import ..averages as av

        λ_bar = av.λ / av.κ;
        μ_bar = av.μ / av.κ;

        γ = av.ρ * av.V / av.κ;

        r_IC = 0.192;
        r_OC = 0.546;
end

module toy_model
        import ..averages as av
        import ..dimensionless_parameters as dp
        import ..dimensionless_parameters.r_IC as r_IC
        import ..dimensionless_parameters.r_OC as r_OC

        η = 1 / ((1 / 2) + (1 / 8) * (r_OC^4 - r_IC^4) / (r_OC - r_IC));

        function density(s::Real, dimless::Bool = true)
                return_value = 0.0;
                if (0.0 <= s < r_IC)
                        return_value = 1.0;
                elseif (r_IC <= s < r_OC)
                        return_value = - (1 / 2) * (s - r_IC) / (r_OC - r_IC) + 1;
                elseif (r_OC <= s <= 1.0)
                        return_value = 1 / 2;
                end

                return ((dimless ? 1.0 : av.ρ) * η * return_value);
        end

        function density_normal_derivative(s::Real, dimless::Bool = true)
                return_value = 0.0;
                if (0.0 <= s < r_IC)
                        return_value = 0.0;
                elseif (r_IC <= s < r_OC)
                        return_value = - (1 / 2) * 1 / (r_OC - r_IC);
                elseif (r_OC <= s <= 1.0)
                        return_value = 0.0;
                end

                return ((dimless ? 1.0 : (av.ρ / av.R)) * η * return_value);
        end

        function mass(s::Real, dimless::Bool = true)
                return_value = 0.0;
                if (0.0 <= s < r_IC)
                        return_value = s^3;
                elseif (r_IC <= s < r_OC)
                        return_value = - (3 * s^4 + 4 * (r_IC - 2 * r_OC) * s^3 + r_IC^4) / (8 * (r_OC - r_IC));
                elseif (r_OC <= s <= 1.0)
                        return_value = (1 / 2) * s^3 + (1 / 8) * (r_OC^4 - r_IC^4) / (r_OC - r_IC);
                end

                return ((dimless ? 1.0 : (av.ρ * av.R^3)) * (4π / 3 * η) * return_value);
        end

        function δ_mass(s::Real, dimless::Bool = true)
                return_value = 0.0;
                if (0.0 <= s < r_IC)
                        return_value = (3 / 2) * ((1 / 2) - s^2) + (1 / 4) * (r_OC^3 - r_IC^3) / (r_OC - r_IC);
                elseif (r_IC <= s < r_OC)
                        return_value = (2 * s^3 + 3 * (r_IC - 2 * r_OC) * s^2 + r_OC^3) / (4 * (r_OC - r_IC)) + (3 / 4);
                elseif (r_OC <= s <= 1.0)
                        return_value = (3 / 4) * (1 - s^2);
                end

                return ((dimless ? 1.0 : (av.ρ * av.R^2)) * (4π / 3 * η) * return_value);
        end

        function potential(s::Real, dimless::Bool = true)
                return_value = - ((s < 1e-12) ? 0.0 : (mass(s, true) / s + δ_mass(s, true)));

                return ((dimless ? 1.0 : av.V) * return_value);
        end

        function potential_normal_derivative(s::Real, dimless::Bool = true)
                return_value = ((s < 1e-12) ? 0.0 : mass(s, true) / s^2);

                return ((dimless ? 1.0 : (av.V / av.R)) * return_value);
        end

        function lambda(s::Real, dimless::Bool = true)
                return_value = 0.0;
                if (0.0 <= s < r_IC)
                        return_value = dp.λ_bar;
                elseif (r_IC <= s < r_OC)
                        return_value = - dp.γ * ((density(s, true) * potential_normal_derivative(s, true))^2 / (density_normal_derivative(s, true) * potential_normal_derivative(s, true)));
                elseif (r_OC <= s <= 1.0)
                        return_value = dp.λ_bar;
                end

                return ((dimless ? 1.0 : av.κ) * return_value);
        end

        function mu(s::Real, dimless::Bool = true)
                return_value = 0.0;
                if (0.0 <= s < r_IC)
                        return_value = dp.μ_bar;
                elseif (r_IC <= s < r_OC)
                        return_value = 0.0;
                elseif (r_OC <= s <= 1.0)
                        return_value = dp.μ_bar;
                end

                return ((dimless ? 1.0 : av.κ) * return_value);
        end

        function pressure_velocity(s::Real, dimless::Bool = true)
                return_value = sqrt((lambda(s, true) + 2 * mu(s, true)) / density(s, true));

                return (dimless ? 1.0 : sqrt(av.κ / av.ρ)) * return_value;
        end

        function shear_velocity(s::Real, dimless::Bool = true)
                return_value = sqrt(mu(s, true) / density(s, true));

                return (dimless ? 1.0 : sqrt(av.κ / av.ρ)) * return_value;
        end
end

module write_LoadDef_file
        using CSV
        using DataFrames

        import ..averages as av
        import ..dimensionless_parameters as dp
        import ..toy_model as tm

        function calculate_LoadDef_array(radial_step_size_in_km::Real = 1.0)
                rows = Vector{NTuple{4, Float64}}();

                regions = [(0.0, dp.r_IC), (dp.r_IC, dp.r_OC), (dp.r_OC, 1.0)];
                for (r_1, r_2) in regions
                        nr_steps = ceil(Int, ((r_2 - r_1) * (av.R / 1e3)) / radial_step_size_in_km);
                        for s in range(r_1, r_2; length = nr_steps + 1)
                                s_region = clamp(s, (r_1 == 0) ? 0.0 : nextfloat(r_1), (r_2 == 1.0) ? 1.0 : prevfloat(r_2));

                                push!(rows, (s * (av.R / 1e3), tm.pressure_velocity(s_region, false) / 1e3, tm.shear_velocity(s_region, false) / 1e3, tm.density(s_region, false) / 1e3));
                        end
                end

                return [row[j] for row in rows, j in 1:4];
        end

        function write_LoadDef_array(filename::String, array::AbstractMatrix)
                df = DataFrame(array, ["r in km", "v_p in km / s", "v_s in km / s", "rho in g / cm^3"]);
                CSV.write(filename, df; delim = ' ', header = false);
        end
end

import ..write_LoadDef_file as mod

function run()
        array = mod.calculate_LoadDef_array(1.0);
        mod.write_LoadDef_array("toy_model.txt", array);
        println("Model file written to toy_model.txt");
end