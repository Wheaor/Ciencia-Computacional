import cobra

archivo_xml = "MODEL1507180028_url.xml"

print("Leyendo modelo SBML...")
modelo = cobra.io.read_sbml_model(archivo_xml)

# Inspección básica en consola
print(f"ID del modelo: {modelo.id}")
print(f"Total de reacciones: {len(modelo.reactions)}")
print(f"Total de metabolitos: {len(modelo.metabolites)}")
print(f"Compartimentos: {modelo.compartments}")
print(f"Función objetivo actual: {modelo.objective}")

# Exportar al JSON definitivo
cobra.io.save_json_model(modelo, "aragem_fba.json")
print("Archivo 'aragem_fba.json' generado con éxito.")