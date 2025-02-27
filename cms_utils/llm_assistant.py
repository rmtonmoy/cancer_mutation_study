
import requests
import json

schema_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/README_CancerMutationCensus_AllData_v101_GRCh37.txt'
frequency_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/data/value_count.txt'

def chat_with_model(prompt, model_size="70b"):
    """
    Send a chat request to the model service.
    Args:
    prompt (str): Your input text
    model_size (str): Either "32b" or "70b"
    """
    BASE_URL = "http://172.22.149.139:8000"

    endpoint = f"{BASE_URL}/v1/chat/{model_size}"
    payload = {
        "messages": [
            {
            "role": "user",
            "content": prompt
            }
        ],
        "stream": False
    }
    response = requests.post(endpoint, json=payload)
    return response.json()

def get_response(prompt):
    response = chat_with_model(prompt, "70b")
    return response['message']['content']

def get_filter(extra_prompt):

    with open(schema_path, "r") as f:
        schema = f.read()

        with open(frequency_path, "r") as f1:
            value_count = f1.read()

            prompt = f"I have a dataset that contains cancer mutation information. It .has the following column names and data content: {schema}. I have loaded the whole document as a pandas dataframe by the name mutation_data. Here is the value count information for each column: {value_count}"
            prompt = prompt + extra_prompt

            response = chat_with_model(prompt, "70b")
            return response['message']['content']


if __name__ == "__main__":
    print(get_filter(" I want to apply interesting filters on the whole dataset to study effects of mutation on protein kinase substrate specificity. Suggest me some interesting  filters as code so that I can use that to filter dataframe data. Also write an explanation why you choose this filter.Give your top 5."))

    #print(get_filter("I want to filter the mutations that indicate some positive relation with ovarian cancer. I want to have at least a few thousands of data"))

    #print(get_response("I have a folder. filled with json files. Write a python script, that takes the path to the folder as input. And then creates an HTML page with one link for each json file in the folder. Once you click that link, it will show the data of that json file in a single page. Each json file has multiple (key,value) pairs. The keys are uniprot_ids and values are a 2D matrix of size 3x3. Each matrix has the following row heards: [Uncertain, Positive, Negative] Each matrix has the following column heards: [Uncertain, Positive, Negative] Feel free to adjust the output based on screen dimension and also use some good-looking css if possible."))