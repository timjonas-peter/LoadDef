module averages
        using CSV
        using DataFrames

        # G has units m^3 / (kg * s^2):
        const G = 6.6743015e-11;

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
                elseif (r_OC <= s < 1.0)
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
                elseif (r_OC <= s < 1.0)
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
                elseif (r_OC <= s < 1.0)
                        return_value = (1 / 2) * s^3 + (1 / 8) * (r_OC^4 - r_IC^4) / (r_OC - r_IC);
                end

                return ((dimless ? 1.0 : av.M) * (4π / 3 * η) * return_value);
        end

        function δ_mass(s::Real, dimless::Bool = true)
                return_value = 0.0;
                if (0.0 <= s < r_IC)
                        return_value = (3 / 2) * ((1 / 2) - s^2) + (1 / 4) * (r_OC^3 - r_IC^3) / (r_OC - r_IC);
                elseif (r_IC <= s < r_OC)
                        return_value = (2 * s^3 + 3 * (r_IC - 2 * r_OC) * s^2 + r_OC^3) / (r_OC - r_IC) + (3 / 4);
                elseif (r_OC <= s < 1.0)
                        return_value = (3 / 4) * (1 - s^2);
                end

                return ((dimless ? 1.0 : (av.M / av.R)) * (4π / 3 * η) * return_value);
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
                elseif (r_OC <= s < 1.0)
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
                elseif (r_OC <= s < 1.0)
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