import pandas as pd

# populations from Mexico

mx_pops = pd.read_csv(
    "~/genome-america/data/resources/24-01-08-LinguisticLabels-Magnus/data/popinfo_mx_linguistic.csv"
)
popinfo_all = pd.read_csv("../../../data/24-03-19-AnalysisFreeze/popinfo.csv")
related_samples_list = pd.read_csv(
    "../../../data/24-03-19-AnalysisFreeze/related-samples.txt",
    header=None,
    names=["sample_id"],
)


def north_mexican():
    pops = ["Pima", "Tarahumara"]
    pops = mx_pops[mx_pops["Ethnicity_Magnus"].isin(pops)].copy()
    pops["Region"] = "NorthOfMexico"
    return pops


def west_mexico():
    """
    Here, we include the purepechas, huicholes, and west nahuas
    """
    pops = ["NahuaWestJal", "NahuaWestCol", "Purepecha", "Huichol"]
    pops = mx_pops[mx_pops["Ethnicity_Magnus"].isin(pops)].copy()
    # put both nahuas together
    pops["Ethnicity_Magnus"] = pops.Ethnicity_Magnus.replace(
        {"NahuaWestJal": "NahuaWest", "NahuaWestCol": "NahuaWest"}
    )
    pops["Region"] = "WestOfMexico"
    return pops


def gulf_of_mexico():
    """
    Here, we include the totonacas, tepehuas, and huastecos
    """
    pops = [
        "NahuaHuastecaVer",
        "NahuaHuastecaSLP",
        "NahuaHuastecaHgo",
        "HuastecoSanLuisPotosi",
        "HuastecoVeracruz",
    ]
    pops = mx_pops[mx_pops["Ethnicity_Magnus"].isin(pops)].copy()
    # put nahuas together and huastecos together
    pops["Ethnicity_Magnus"] = pops.Ethnicity_Magnus.replace(
        {
            "NahuaHuastecaVer": "NahuaEast",
            "NahuaHuastecaSLP": "NahuaEast",
            "NahuaHuastecaHgo": "NahuaEast",
        }
    )
    pops["Ethnicity_Magnus"] = pops.Ethnicity_Magnus.replace(
        {"HuastecoSanLuisPotosi": "Huasteco", "HuastecoVeracruz": "Huasteco"}
    )
    pops["Region"] = "GulfOfMexico"
    return pops


def central_mexico():
    pops = ["Mazahua", "NahuaMorX", "NahuaMorC", "NahuaPueCentral"]
    pops = mx_pops[mx_pops["Ethnicity_Magnus"].isin(pops)].copy()
    # put nahuas together
    pops["Ethnicity_Magnus"] = pops.Ethnicity_Magnus.replace(
        {
            "NahuaMorX": "NahuaCentral",
            "NahuaMorC": "NahuaCentral",
            "NahuaPueCentral": "NahuaCentral",
        }
    )
    pops["Region"] = "CentralMexico"
    return pops


def oaxaca():
    pops = ["Mixe", "Mazateco"]
    pops = mx_pops[mx_pops["Ethnicity_Magnus"].isin(pops)].copy()
    pops["Region"] = "Oaxaca"
    return pops


def maya():
    pops = ["MayaCampeche", "MayaYucatan", "MayaQuintanaRoo", "Tzotzil"]
    pops = mx_pops[mx_pops["Ethnicity_Magnus"].isin(pops)].copy()
    # put mayas together
    pops["Ethnicity_Magnus"] = pops.Ethnicity_Magnus.replace(
        {"MayaCampeche": "Maya", "MayaYucatan": "Maya", "MayaQuintanaRoo": "Maya"}
    )
    pops["Region"] = "Maya"
    return pops


def mexican_populations():
    pops = pd.concat(
        [
            north_mexican(),
            west_mexico(),
            gulf_of_mexico(),
            central_mexico(),
            oaxaca(),
            maya(),
        ]
    )
    pops['Population'] = pops['Ethnicity_Magnus']
    return pops


## now southamerican populations


def north_colombia():
    pops = ["Colombian"]
    pops = popinfo_all[popinfo_all["Ethnicity"].isin(pops)].copy()
    pops["Region"] = "CentralSouthAmerica"
    return pops


def tupi():
    pops = ["Surui", "Karitiana"]
    pops = popinfo_all[popinfo_all["Ethnicity"].isin(pops)].copy()
    # call this tupi
    pops['Ethnicity'] = "Tupi"
    pops["Region"] = "Amazonia"
    return pops


def andean():
    pops = ["PunoPeruvian"]
    pops = popinfo_all[popinfo_all["Ethnicity"].isin(pops)].copy()
    pops["Region"] = "Andes"
    return pops


def southamerican_populations():
    pops = pd.concat([north_colombia(), tupi(), andean()])
    pops['Population'] = pops['Ethnicity']
    return pops


def global_populaions():
    pops = ["GBR", "IBS"]
    pops = popinfo_all[popinfo_all["Ethnicity"].isin(pops)].copy()
    pops["Ethnicity"] = "European"
    pops["Region"] = "Europe"
    pops['Population'] = pops['Ethnicity']
    pops = pops.sample(15)

    pops2 = ["Yoruba"]
    pops2 = popinfo_all[popinfo_all["Ethnicity"].isin(pops2)].copy()
    pops2["Ethnicity"] = "Yoruba"
    pops2["Region"] = "Africa"
    pops2['Population'] = pops2['Ethnicity']
    pops2 = pops2.sample(15)
    return pd.concat([pops, pops2])


def make_popinfo():
    """
    This function creates the popinfo file
    """
    # american populations
    ame_pops = pd.concat([mexican_populations(), southamerican_populations()])
    ame_pops = ame_pops[['sample_id', 'Population', 'Region', 'Indigenous_ancestry_prop']]

    # exlude related samples
    ame_pops = ame_pops[~ame_pops['sample_id'].isin(related_samples_list['sample_id'])]

    # minimum indigenous ancestry should be 90%
    ame_pops = ame_pops[ame_pops['Indigenous_ancestry_prop'] > 0.9]

    # First, group by 'Population', then apply a lambda function to sort values by 'Ind_ac' and keep the top 20
    top_15_per_group = ame_pops.groupby('Population').apply(lambda x: x.sort_values('Indigenous_ancestry_prop', ascending=False).head(15))
    top_15_per_group = top_15_per_group.reset_index(drop=True)


    global_pops = global_populaions()
    global_pops = global_pops[['sample_id', 'Population', 'Region', 'Indigenous_ancestry_prop']]

    all_pops = pd.concat([top_15_per_group, global_pops])
    return all_pops


def main():
    popinfo = make_popinfo()
    # add a group column to stratify cross coalescence rates

    def determine_group(population):
        if population == 'European':
            return 'European'
        elif population == 'Yoruba':
            return 'Yoruba'
        else:
            return 'Indigenous'

    popinfo['group'] = popinfo['Population'].apply(determine_group)

    popinfo.to_csv("data/popinfo.csv", index=False)
    popinfo[['sample_id']].to_csv("data/samples.txt", index=False, header=False)


if __name__ == "__main__":
    main()

