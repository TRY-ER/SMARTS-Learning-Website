import json
import os
from flask import Flask, render_template, request, jsonify, redirect, url_for, flash
from rdkit import Chem
from rdkit.Chem import Draw, AllChem
import io
import base64

app = Flask(__name__)
app.secret_key = 'your_secret_key_here'  # Change this in production

COMPOUNDS_FILE = 'compounds.json'

def load_compounds():
    """Load compounds from JSON file"""
    if os.path.exists(COMPOUNDS_FILE):
        with open(COMPOUNDS_FILE, 'r') as f:
            compounds_data = json.load(f)
        # Convert to internal format with molecule objects
        compounds = []
        for idx, compound_data in enumerate(compounds_data):
            mol = Chem.MolFromSmiles(compound_data['smiles'])
            if mol is not None:
                compounds.append({
                    'id': compound_data.get('id', idx + 1),
                    'name': compound_data['name'],
                    'smiles': compound_data['smiles'],
                    'mol': mol
                })
        return compounds
    return []

def save_compounds(compounds_list):
    """Save compounds to JSON file (without molecule objects)"""
    compounds_data = []
    for compound in compounds_list:
        compounds_data.append({
            'id': compound['id'],
            'name': compound['name'],
            'smiles': compound['smiles']
        })
    with open(COMPOUNDS_FILE, 'w') as f:
        json.dump(compounds_data, f, indent=2)

# Load compounds at startup
compounds = load_compounds()

# Custom template filter to convert molecule to base64 image
@app.template_filter('mol_to_base64')
def mol_to_base64(mol):
    if mol is None:
        return ''
    img = Draw.MolToImage(mol, size=(200, 200))
    buffered = io.BytesIO()
    img.save(buffered, format="PNG")
    return base64.b64encode(buffered.getvalue()).decode()

@app.route('/')
@app.route('/page/<int:page>')
def index(page=1):
    # Pagination settings
    per_page = 10  # Show 10 compounds per page
    
    # Calculate pagination
    total_compounds = len(compounds)
    total_pages = (total_compounds + per_page - 1) // per_page
    start_idx = (page - 1) * per_page
    end_idx = min(start_idx + per_page, total_compounds)
    
    # Get compounds for current page
    paginated_compounds = compounds[start_idx:end_idx]
    
    # Calculate display range
    start_display = start_idx + 1 if total_compounds > 0 else 0
    end_display = end_idx
    
    return render_template('index.html', 
                         compounds=paginated_compounds,
                         page=page,
                         total_pages=total_pages,
                         total_compounds=total_compounds,
                         per_page=per_page,
                         start_display=start_display,
                         end_display=end_display)

@app.route('/add')
def add_compound_form():
    return render_template('add_compound.html')

@app.route('/add_compound', methods=['POST'])
def add_compound():
    name = request.form.get('name', '').strip()
    smiles = request.form.get('smiles', '').strip()
    
    if not name or not smiles:
        flash('Name and SMILES are required!', 'error')
        return redirect(url_for('add_compound_form'))
    
    # Validate SMILES
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        flash('Invalid SMILES string!', 'error')
        return redirect(url_for('add_compound_form'))
    
    # Check if compound already exists (by SMILES)
    for compound in compounds:
        if compound['smiles'] == smiles:
            flash(f'Compound with SMILES "{smiles}" already exists!', 'warning')
            return redirect(url_for('index'))
    
    # Add compound with new ID
    new_id = max([c['id'] for c in compounds], default=0) + 1
    compounds.append({
        'id': new_id,
        'name': name,
        'smiles': smiles,
        'mol': mol
    })
    
    # Save to file
    save_compounds(compounds)
    
    flash(f'Compound "{name}" added successfully!', 'success')
    return redirect(url_for('index'))

@app.route('/filter', methods=['POST'])
@app.route('/filter/page/<int:page>', methods=['GET', 'POST'])
def filter_compounds(page=1):
    # Get SMARTS from form (POST) or query string (GET for pagination)
    if request.method == 'POST':
        smarts = request.form.get('smarts', '').strip()
    else:
        smarts = request.args.get('smarts', '').strip()
    
    if not smarts:
        flash('SMARTS pattern is required!', 'error')
        return redirect(url_for('index'))
    
    # Validate SMARTS
    try:
        pattern = Chem.MolFromSmarts(smarts)
        if pattern is None:
            flash('Invalid SMARTS pattern!', 'error')
            return redirect(url_for('index'))
    except Exception as e:
        flash(f'Error in SMARTS pattern: {str(e)}', 'error')
        return redirect(url_for('index'))
    
    # Filter compounds
    filtered = []
    for compound in compounds:
        if compound['mol'].HasSubstructMatch(pattern):
            filtered.append(compound)
    
    # Pagination settings for filtered results
    per_page = 10
    total_filtered = len(filtered)
    total_pages = (total_filtered + per_page - 1) // per_page
    start_idx = (page - 1) * per_page
    end_idx = min(start_idx + per_page, total_filtered)
    
    # Get compounds for current page
    paginated_filtered = filtered[start_idx:end_idx]
    
    # Calculate display range
    start_display = start_idx + 1 if total_filtered > 0 else 0
    end_display = end_idx
    
    return render_template('index.html', 
                         compounds=paginated_filtered,
                         page=page,
                         total_pages=total_pages,
                         total_compounds=total_filtered,
                         per_page=per_page,
                         start_display=start_display,
                         end_display=end_display,
                         filtered=True,
                         smarts_pattern=smarts)

@app.route('/clear_filter')
def clear_filter():
    return redirect(url_for('index'))

@app.route('/delete/<int:compound_id>')
def delete_compound(compound_id):
    global compounds
    compounds = [c for c in compounds if c['id'] != compound_id]
    flash('Compound deleted successfully!', 'success')
    return redirect(url_for('index'))

@app.route('/reactions')
def reactions_page():
    return render_template('reactions.html')

@app.route('/api/simulate_reaction', methods=['POST'])
def simulate_reaction():
    data = request.json
    reactant_smiles_str = data.get('reactant', '').strip()
    reaction_smarts = data.get('reaction', '').strip()

    if not reactant_smiles_str or not reaction_smarts:
        return jsonify({'error': 'Reactant SMILES and Reaction SMARTS are required'}), 400

    try:
        rxn = AllChem.ReactionFromSmarts(reaction_smarts)
        if rxn is None:
            return jsonify({'error': 'Invalid Reaction SMARTS'}), 400

        # Handle multiple reactants separated by '.'
        reactant_smiles_list = [s.strip() for s in reactant_smiles_str.split('.') if s.strip()]
        reactant_mols = []
        reactants_info = []

        for s in reactant_smiles_list:
            mol = Chem.MolFromSmiles(s)
            if mol is None:
                return jsonify({'error': f'Invalid Reactant SMILES: {s}'}), 400
            reactant_mols.append(mol)
            reactants_info.append({
                'smiles': s,
                'img': mol_to_base64(mol)
            })

        expected_reactants = rxn.GetNumReactantTemplates()
        if len(reactant_mols) != expected_reactants:
            return jsonify({'error': f'Reaction requires {expected_reactants} reactant(s), but {len(reactant_mols)} were provided (use "." to separate multiple reactants).'}), 400

        products = rxn.RunReactants(tuple(reactant_mols))
        
        results = []
        # RunReactants returns a tuple of tuples. Each outer tuple is a possible reaction path,
        # containing inner tuple of product molecules.
        for prod_tuple in products:
            path_results = []
            for prod_mol in prod_tuple:
                # Sanitize product
                try:
                    Chem.SanitizeMol(prod_mol)
                    path_results.append({
                        'smiles': Chem.MolToSmiles(prod_mol),
                        'img': mol_to_base64(prod_mol)
                    })
                except:
                    pass # Skip un-sanitizable products
            
            if path_results:
                results.append(path_results)

        return jsonify({
            'reactants': reactants_info,
            'products': results,
            'num_paths': len(results)
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500

if __name__ == '__main__':
    app.run(debug=True)